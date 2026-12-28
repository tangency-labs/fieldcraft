use super::*;

pub(super) fn check_protected_target(path: &Path) -> Result<()> {
    if let Some(kind) = fieldcraft_io::fs::protected_extension_kind(path).or_else(|| fieldcraft_io::fs::protected_kind(path)) {
        return Err(EngineError::invalid("path", format!("{} is a {kind}; a report never replaces one (choose another file name)", path.display())));
    }
    Ok(())
}

pub(super) fn parse_format(p: &Value, path: &Path) -> Result<ReportFormat> {
    let ext = path.extension().and_then(|e| e.to_str());
    let inferred = ext.and_then(ReportFormat::from_extension);
    match p.get("format").filter(|v| !v.is_null()) {
        None => inferred.ok_or_else(|| {
            EngineError::invalid("path", "cannot infer report format from file extension; use .md, .html, .htm or .json, or set `format` explicitly")
        }),
        Some(v) => {
            let text = v.as_str().ok_or_else(|| EngineError::param("format", ProblemKind::NotText))?;
            let fmt = ReportFormat::parse(text).ok_or_else(|| EngineError::invalid("format", "must be \"markdown\", \"html\" or \"json\""))?;
            if let Some(ext_str) = ext
                && inferred != Some(fmt)
            {
                return Err(EngineError::invalid(
                    "format",
                    format!("format `{}` does not match file extension `.{ext_str}` (expected {})", fmt.id(), fmt.expected_extensions()),
                ));
            }
            Ok(fmt)
        }
    }
}

pub(super) fn clean_default_stem(raw: &str) -> Option<String> {
    let stem = Path::new(raw).file_stem()?.to_str()?;
    let cleaned: String = stem.chars().filter(|c| !c.is_control()).collect();
    let trimmed = cleaned.trim();
    (!trimmed.is_empty()).then(|| trimmed.to_string())
}

pub(super) fn parse_title(s: &Session, p: &Value) -> Result<String> {
    match p.get("title").filter(|v| !v.is_null()) {
        Some(v) => {
            let raw = v.as_str().ok_or_else(|| EngineError::param("title", ProblemKind::NotText))?;
            if raw.chars().any(char::is_control) {
                return Err(EngineError::invalid("title", "must not contain control characters"));
            }
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                return Err(EngineError::invalid("title", "must not be empty"));
            }
            if trimmed.len() > MAX_TITLE_BYTES {
                return Err(EngineError::invalid("title", format!("is {} bytes; at most {MAX_TITLE_BYTES} bytes are allowed", trimmed.len())));
            }
            Ok(trimmed.to_string())
        }
        None => {
            let default = if let Some(sample) = s.sample {
                format!("FieldCraft Engineering Report — {sample}")
            } else if let Some(stem) = s.path.as_deref().and_then(clean_default_stem) {
                format!("FieldCraft Engineering Report — {stem}")
            } else if let Some(stem) = s.sources.design.as_ref().and_then(|d| clean_default_stem(d.path())) {
                format!("FieldCraft Engineering Report — {stem}")
            } else {
                "FieldCraft Engineering Report".to_string()
            };
            Ok(default)
        }
    }
}

pub(super) fn parse_steps(s: &Session, p: &Value, warnings: &mut Vec<String>) -> Result<Vec<(String, Arc<StepResult>)>> {
    let explicit = match p.get("steps").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => {
            let arr = v.as_array().ok_or_else(|| EngineError::param("steps", ProblemKind::NotAList { max: MAX_REPORT_STEPS, what: "step names" }))?;
            if arr.len() > MAX_REPORT_STEPS {
                return Err(EngineError::invalid("steps", format!("at most {MAX_REPORT_STEPS} steps may be included, got {}", arr.len())));
            }
            if arr.is_empty() {
                None
            } else {
                let mut seen = BTreeSet::new();
                let mut names = Vec::with_capacity(arr.len());
                for (i, item) in arr.iter().enumerate() {
                    let name = item.as_str().ok_or_else(|| EngineError::param(format!("steps/{i}"), ProblemKind::NotText))?;
                    if name.trim().is_empty() {
                        return Err(EngineError::invalid(format!("steps/{i}"), "step name must not be empty"));
                    }
                    if !seen.insert(name.to_string()) {
                        return Err(EngineError::invalid("steps", format!("duplicate step `{name}`")));
                    }
                    names.push(name.to_string());
                }
                Some(names)
            }
        }
    };

    if let Some(names) = explicit {
        let mut selected = Vec::with_capacity(names.len());
        for name in names {
            match s.latest_result(&name) {
                Some((res, true)) => selected.push((name, Arc::clone(res))),
                Some((_, false)) => {
                    return Err(EngineError::invalid(
                        "steps",
                        format!("step `{name}` is stale (the model changed since it was solved); solve it again"),
                    ));
                }
                None => {
                    let solved: Vec<&str> = s.result_steps().map(|(n, _)| n).collect();
                    let hint = if solved.is_empty() { "no step is solved yet".to_string() } else { format!("solved steps: {}", solved.join(", ")) };
                    return Err(EngineError::invalid("steps", format!("step `{name}` has no result; {hint}")));
                }
            }
        }
        return Ok(selected);
    }

    let mut current_names = Vec::new();
    let mut stale_names = Vec::new();
    let mut seen = BTreeSet::new();
    for step in s.model.steps() {
        if let Some((_, current)) = s.latest_result(&step.name) {
            seen.insert(step.name.clone());
            if current {
                current_names.push(step.name.clone());
            } else {
                stale_names.push(step.name.clone());
            }
        }
    }
    for (name, current) in s.result_steps() {
        if seen.insert(name.to_string()) {
            if current {
                current_names.push(name.to_string());
            } else {
                stale_names.push(name.to_string());
            }
        }
    }
    for stale in &stale_names {
        warnings.push(format!("omitted stale step `{stale}` (the model changed since it was solved; solve it again to include it)"));
    }
    if current_names.is_empty() {
        let detail = if stale_names.is_empty() {
            "no solved step is available; solve a step before writing a report".to_string()
        } else {
            format!("no current solved step is available (stale steps: {}); solve them again", stale_names.join(", "))
        };
        return Err(EngineError::Params(detail));
    }
    if current_names.len() > MAX_REPORT_STEPS {
        return Err(EngineError::invalid(
            "steps",
            format!(
                "model has {} current solved steps, exceeding the cap of {MAX_REPORT_STEPS}; select up to {MAX_REPORT_STEPS} steps via `steps`",
                current_names.len()
            ),
        ));
    }
    let mut selected = Vec::with_capacity(current_names.len());
    for name in current_names {
        if let Some((res, true)) = s.latest_result(&name) {
            selected.push((name, Arc::clone(res)));
        }
    }
    Ok(selected)
}

pub(super) fn parse_fields(p: &Value) -> Result<Option<Vec<Field>>> {
    let Some(v) = p.get("fields").filter(|v| !v.is_null()) else {
        return Ok(None);
    };
    let arr = v.as_array().ok_or_else(|| EngineError::param("fields", ProblemKind::NotAList { max: MAX_REPORT_FIELDS, what: "field ids" }))?;
    if arr.len() > MAX_REPORT_FIELDS {
        return Err(EngineError::invalid("fields", format!("at most {MAX_REPORT_FIELDS} fields may be requested, got {}", arr.len())));
    }
    if arr.is_empty() {
        return Ok(None);
    }
    let mut seen = BTreeSet::new();
    let mut out = Vec::with_capacity(arr.len());
    for (i, item) in arr.iter().enumerate() {
        let id = item.as_str().ok_or_else(|| EngineError::param(format!("fields/{i}"), ProblemKind::NotText))?;
        let field = Field::parse(id)
            .ok_or_else(|| EngineError::invalid(format!("fields/{i}"), format!("unknown field `{id}` (use a supported nodal contour field id)")))?;
        if !seen.insert(field.id()) {
            return Err(EngineError::invalid("fields", format!("duplicate field `{}`", field.id())));
        }
        out.push(field);
    }
    Ok(Some(out))
}

pub(super) fn parse_sets(model: &Model, p: &Value) -> Result<Option<Vec<String>>> {
    let Some(v) = p.get("sets").filter(|v| !v.is_null()) else {
        return Ok(None);
    };
    let arr = v.as_array().ok_or_else(|| EngineError::param("sets", ProblemKind::NotAList { max: MAX_REPORT_SETS, what: "set names" }))?;
    if arr.len() > MAX_REPORT_SETS {
        return Err(EngineError::invalid("sets", format!("at most {MAX_REPORT_SETS} sets may be requested, got {}", arr.len())));
    }
    if arr.is_empty() {
        return Ok(None);
    }
    let mut seen = BTreeSet::new();
    let mut out = Vec::with_capacity(arr.len());
    for (i, item) in arr.iter().enumerate() {
        let name = item.as_str().ok_or_else(|| EngineError::param(format!("sets/{i}"), ProblemKind::NotText))?;
        if name.trim().is_empty() {
            return Err(EngineError::invalid(format!("sets/{i}"), "set name must not be empty"));
        }
        if model.set(name).is_none() {
            return Err(EngineError::invalid(format!("sets/{i}"), format!("unknown set `{name}`")));
        }
        if !seen.insert(name.to_string()) {
            return Err(EngineError::invalid("sets", format!("duplicate set `{name}`")));
        }
        out.push(name.to_string());
    }
    Ok(Some(out))
}

pub(super) fn parse_top(p: &Value) -> Result<usize> {
    match p.get("top") {
        None | Some(Value::Null) => Ok(1),
        Some(v) => v
            .as_u64()
            .and_then(|n| usize::try_from(n).ok())
            .filter(|n| (1..=MAX_REPORT_TOP).contains(n))
            .ok_or_else(|| EngineError::param("top", ProblemKind::NotAWholeNumber { min: 1, max: MAX_REPORT_TOP as i64 })),
    }
}

pub(super) fn parse_image_specs(p: &Value) -> Result<Vec<ImageInput>> {
    let Some(v) = p.get("images").filter(|v| !v.is_null()) else {
        return Ok(Vec::new());
    };
    let arr = v.as_array().ok_or_else(|| EngineError::param("images", ProblemKind::NotAList { max: MAX_REPORT_IMAGES, what: "images" }))?;
    if arr.len() > MAX_REPORT_IMAGES {
        return Err(EngineError::invalid("images", format!("at most {MAX_REPORT_IMAGES} images may be attached, got {}", arr.len())));
    }
    let mut specs = Vec::with_capacity(arr.len());
    for (i, item) in arr.iter().enumerate() {
        match item {
            Value::String(raw) => {
                validate_raw_image_path(raw, &format!("images/{i}"))?;
                specs.push(ImageInput { raw_path: raw.clone(), caption: None });
            }
            Value::Object(obj) => {
                for key in obj.keys() {
                    if key != "path" && key != "caption" {
                        return Err(EngineError::invalid(
                            format!("images/{i}"),
                            format!("unknown key `{key}` in image entry (accepted keys: path, caption)"),
                        ));
                    }
                }
                let raw =
                    obj.get("path").and_then(Value::as_str).ok_or_else(|| EngineError::param(format!("images/{i}/path"), ProblemKind::NotAPath))?;
                validate_raw_image_path(raw, &format!("images/{i}/path"))?;
                let caption = match obj.get("caption").filter(|c| !c.is_null()) {
                    None => None,
                    Some(c) => {
                        let text = c.as_str().ok_or_else(|| EngineError::param(format!("images/{i}/caption"), ProblemKind::NotText))?;
                        if text.chars().any(char::is_control) {
                            return Err(EngineError::invalid(format!("images/{i}/caption"), "caption must not contain control characters"));
                        }
                        let trimmed = text.trim();
                        if trimmed.len() > MAX_CAPTION_BYTES {
                            return Err(EngineError::invalid(
                                format!("images/{i}/caption"),
                                format!("caption is {} bytes; at most {MAX_CAPTION_BYTES} bytes are allowed", trimmed.len()),
                            ));
                        }
                        (!trimmed.is_empty()).then(|| trimmed.to_string())
                    }
                };
                specs.push(ImageInput { raw_path: raw.to_string(), caption });
            }
            _ => {
                return Err(EngineError::invalid(
                    format!("images/{i}"),
                    "each image must be a PNG file path string or an object with `path` and optional `caption`",
                ));
            }
        }
    }
    Ok(specs)
}

pub(super) fn validate_raw_image_path(raw: &str, key: &str) -> Result<()> {
    if raw.trim().is_empty() || raw.len() > fieldcraft_io::MAX_PATH_LEN || raw.contains('\0') {
        return Err(EngineError::param(key, ProblemKind::NotAPath));
    }
    Ok(())
}

/// Validate PNG framing: 8-byte signature, leading 13-byte `IHDR` with non-zero dimensions,
/// bounded chunk lengths covering the whole buffer, at least one `IDAT` chunk, and a terminating
/// 0-byte `IEND` chunk.
pub(super) fn validate_png(bytes: &[u8]) -> std::result::Result<(u32, u32), &'static str> {
    if bytes.len() < PNG_MAGIC.len() || !bytes.starts_with(&PNG_MAGIC) {
        return Err("missing 8-byte PNG header");
    }
    let mut offset = PNG_MAGIC.len();
    let mut dims = None;
    let mut saw_idat = false;
    let mut chunk_index = 0usize;
    loop {
        let Some(header) = bytes.get(offset..offset.saturating_add(8)) else {
            return Err("truncated PNG chunk header");
        };
        let len = u32::from_be_bytes([header[0], header[1], header[2], header[3]]) as usize;
        let kind = &header[4..8];
        let data_start = offset.checked_add(8).ok_or("PNG chunk length overflow")?;
        let data_end = data_start.checked_add(len).ok_or("PNG chunk length overflow")?;
        let next = data_end.checked_add(4).ok_or("PNG chunk length overflow")?;
        if next > bytes.len() {
            return Err("truncated PNG chunk data");
        }
        if chunk_index == 0 {
            if kind != b"IHDR" || len != 13 {
                return Err("missing or invalid PNG IHDR chunk");
            }
            let Some(ihdr) = bytes.get(data_start..data_end) else {
                return Err("truncated PNG IHDR chunk");
            };
            let w = u32::from_be_bytes([ihdr[0], ihdr[1], ihdr[2], ihdr[3]]);
            let h = u32::from_be_bytes([ihdr[4], ihdr[5], ihdr[6], ihdr[7]]);
            if w == 0 || h == 0 {
                return Err("invalid zero PNG dimensions");
            }
            dims = Some((w, h));
        } else if kind == b"IDAT" {
            saw_idat = true;
        } else if kind == b"IEND" {
            if len != 0 {
                return Err("invalid non-empty PNG IEND chunk");
            }
            if !saw_idat {
                return Err("missing PNG IDAT chunk");
            }
            if next != bytes.len() {
                return Err("trailing bytes after PNG IEND chunk");
            }
            return dims.ok_or("missing PNG IHDR chunk");
        }
        offset = next;
        chunk_index += 1;
    }
}

/// Resolve `path` to an absolute, lexically normalized path (without Windows verbatim prefix).
pub(super) fn normalize_absolute(path: &Path) -> PathBuf {
    let abs = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
    let plain = fieldcraft_io::roots::without_verbatim(&abs);
    let mut out = PathBuf::new();
    for comp in plain.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if matches!(out.components().next_back(), Some(Component::Normal(_))) {
                    out.pop();
                } else if !matches!(out.components().next_back(), Some(Component::RootDir | Component::Prefix(_))) {
                    out.push(comp.as_os_str());
                }
            }
            other => out.push(other.as_os_str()),
        }
    }
    if out.as_os_str().is_empty() { plain } else { out }
}

/// Canonicalize `path` when possible (or its existing parent joined with its file name), stripping
/// Windows verbatim prefixes so symlinked/relative/case-variant targets compare reliably.
fn canonical_or_normalized(path: &Path) -> PathBuf {
    let abs = normalize_absolute(path);
    if let Ok(canon) = std::fs::canonicalize(&abs) {
        return fieldcraft_io::roots::without_verbatim(&canon);
    }
    if let (Some(parent), Some(name)) = (abs.parent(), abs.file_name())
        && let Ok(canon_parent) = std::fs::canonicalize(parent)
    {
        return fieldcraft_io::roots::without_verbatim(&canon_parent).join(name);
    }
    abs
}

/// Whether `a` and `b` refer to the same file path (handling relative paths, `.`/`..`, symlinks,
/// and Windows case-insensitivity).
pub(super) fn same_file_path(a: &Path, b: &Path) -> bool {
    let ca = canonical_or_normalized(a);
    let cb = canonical_or_normalized(b);
    #[cfg(windows)]
    {
        ca.to_string_lossy().eq_ignore_ascii_case(&cb.to_string_lossy())
    }
    #[cfg(not(windows))]
    {
        ca == cb
    }
}

/// Compute a deterministic relative path with `/` separators from `base_dir` to `target`, falling
/// back to a forward-slash form of `target` when they share no common prefix (e.g. different drives).
/// Both paths are resolved to absolute, normalized forms first so relative inputs (preserved by
/// unconfined sessions) are interpreted relative to the working directory.
pub(super) fn relative_markdown_path(report_path: &Path, image_path: &Path) -> String {
    let abs_report = normalize_absolute(report_path);
    let abs_image = normalize_absolute(image_path);
    let base = abs_report.parent().unwrap_or_else(|| Path::new(""));
    let base_comps: Vec<Component<'_>> = base.components().collect();
    let target_comps: Vec<Component<'_>> = abs_image.components().collect();

    let mut common = 0usize;
    while common < base_comps.len() && common < target_comps.len() && base_comps[common] == target_comps[common] {
        common += 1;
    }

    let same_root = match (base_comps.first(), target_comps.first()) {
        (Some(Component::Prefix(a)), Some(Component::Prefix(b))) => a == b,
        (Some(Component::Prefix(_)), _) | (_, Some(Component::Prefix(_))) => false,
        (Some(Component::RootDir), Some(Component::RootDir)) => true,
        (Some(Component::RootDir), _) | (_, Some(Component::RootDir)) => false,
        _ => true,
    };

    let rel: PathBuf = if same_root {
        let mut out = PathBuf::new();
        for comp in base_comps.iter().skip(common) {
            if matches!(comp, Component::Normal(_)) {
                out.push("..");
            }
        }
        for comp in target_comps.iter().skip(common) {
            out.push(comp.as_os_str());
        }
        if out.as_os_str().is_empty() { abs_image } else { out }
    } else {
        abs_image
    };

    rel.to_string_lossy().replace('\\', "/")
}

pub(super) fn load_images(s: &Session, specs: &[ImageInput], report_path: &Path, format: ReportFormat) -> Result<Vec<LoadedImage>> {
    let mut loaded = Vec::with_capacity(specs.len());
    let mut embedded_budget = 0usize;
    for (i, spec) in specs.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let field_path = format!("images/{i}/path");
        let resolved = typed_path::resolve(&spec.raw_path);
        let checked = s.checked_path(&resolved, Access::Read)?;
        if same_file_path(report_path, Path::new(&checked)) {
            return Err(EngineError::invalid(
                "path",
                format!("report output path `{}` must not overwrite attached image `{checked}`", report_path.display()),
            ));
        }
        let bytes = fieldcraft_io::fs::read_capped(Path::new(&checked), MAX_IMAGE_BYTES as u64).map_err(|e| match e {
            fieldcraft_io::Error::Limit(msg) => EngineError::invalid(field_path.clone(), msg),
            other => EngineError::File(other),
        })?;
        let (width, height) =
            validate_png(&bytes).map_err(|why| EngineError::invalid(field_path.clone(), format!("`{checked}` is not a valid PNG image ({why})")))?;
        let encoded_len = 4usize.saturating_mul(bytes.len().div_ceil(3));
        if format == ReportFormat::Html {
            embedded_budget = embedded_budget.saturating_add(encoded_len);
            if embedded_budget > MAX_REPORT_BYTES {
                return Err(EngineError::invalid(
                    "images",
                    format!("embedded PNG images exceed the total report size cap of {} MiB", MAX_REPORT_BYTES >> 20),
                ));
            }
        }
        let sha256 = fieldcraft_io::sha256_hex(&bytes);
        let md_path = relative_markdown_path(report_path, Path::new(&checked));
        loaded.push(LoadedImage {
            meta: ReportImageEntry {
                index: i + 1,
                path: md_path,
                source_path: checked,
                caption: spec.caption.clone(),
                bytes: bytes.len(),
                sha256,
                width: Some(width),
                height: Some(height),
            },
            bytes,
        });
    }
    Ok(loaded)
}

pub(super) fn express_opt(display: &DisplaySystem, quantity: Quantity, si: f64) -> Result<f64> {
    let v = display.express(quantity, si).map_err(|e| EngineError::Params(format!("converting {}: {e}", quantity.name())))?;
    if !v.is_finite() {
        return Err(EngineError::Params(format!("displayed {} overflows the selected units", quantity.name())));
    }
    Ok(v)
}

pub(super) fn express_vec3(display: &DisplaySystem, quantity: Quantity, si: [f64; 3]) -> Result<[f64; 3]> {
    Ok([express_opt(display, quantity, si[0])?, express_opt(display, quantity, si[1])?, express_opt(display, quantity, si[2])?])
}

pub(super) fn express_vec2(display: &DisplaySystem, quantity: Quantity, si: [f64; 2]) -> Result<[f64; 2]> {
    Ok([express_opt(display, quantity, si[0])?, express_opt(display, quantity, si[1])?])
}

pub(super) fn format_qty(display: &DisplaySystem, quantity: Quantity, si: f64) -> String {
    match quantity.format(si, display) {
        Ok(text) => text,
        Err(_) => format_number(si),
    }
}

pub(super) fn format_vec3_qty(display: &DisplaySystem, quantity: Quantity, si: [f64; 3]) -> String {
    let sym = display.symbol(quantity);
    let vals: Vec<String> = si
        .iter()
        .map(|&x| match display.express(quantity, x) {
            Ok(v) if v.is_finite() => format_number(v),
            _ => format_number(x),
        })
        .collect();
    if sym == "1" { format!("[{}, {}, {}]", vals[0], vals[1], vals[2]) } else { format!("[{}, {}, {}] {sym}", vals[0], vals[1], vals[2]) }
}

pub(super) fn format_vec2_qty(display: &DisplaySystem, quantity: Quantity, si: [f64; 2]) -> String {
    let sym = display.symbol(quantity);
    let vals: Vec<String> = si
        .iter()
        .map(|&x| match display.express(quantity, x) {
            Ok(v) if v.is_finite() => format_number(v),
            _ => format_number(x),
        })
        .collect();
    if sym == "1" { format!("[{}, {}]", vals[0], vals[1]) } else { format!("[{}, {}] {sym}", vals[0], vals[1]) }
}

pub(super) fn format_dir_qty(display: &DisplaySystem, quantity: Quantity, dir: fieldcraft_model::Directional) -> String {
    match dir {
        fieldcraft_model::Directional::Isotropic(v) => format_qty(display, quantity, v),
        fieldcraft_model::Directional::Orthotropic(v) => format_vec3_qty(display, quantity, v),
    }
}

pub(super) fn build_unit_map(display: &DisplaySystem) -> BTreeMap<String, String> {
    let quantities = [
        Quantity::Length,
        Quantity::Area,
        Quantity::Volume,
        Quantity::Mass,
        Quantity::RotaryInertia,
        Quantity::Density,
        Quantity::Time,
        Quantity::Frequency,
        Quantity::Velocity,
        Quantity::Acceleration,
        Quantity::Force,
        Quantity::Moment,
        Quantity::Pressure,
        Quantity::ForcePerLength,
        Quantity::ForcePerVolume,
        Quantity::Stiffness,
        Quantity::Damping,
        Quantity::Energy,
        Quantity::Power,
        Quantity::VolumeFlow,
        Quantity::MassFlow,
        Quantity::Temperature,
        Quantity::TemperatureDifference,
        Quantity::ThermalConductivity,
        Quantity::SpecificHeat,
        Quantity::ThermalExpansion,
        Quantity::HeatTransferCoefficient,
        Quantity::HeatFlux,
        Quantity::HeatGeneration,
        Quantity::Angle,
    ];
    quantities.into_iter().map(|q| (q.name().to_string(), display.symbol(q).to_string())).collect()
}
