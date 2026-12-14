//! `cargo xtask icons --from DIR [ID…]`: the icon masters from the icon library's exported artboards.
//!
//! The library is one multi-artboard VectorCraft file (`assets/icons/fieldcraft-icons.vectorcraft`);
//! every 64 × 64 artboard is an icon whose name is its id. VectorCraft exports each artboard as
//! SVG (`vectorcraft-cli info` lists them; `vectorcraft-cli convert LIBRARY DIR/<id>.svg --artboard I`
//! writes one), and this task rewrites every `DIR/<id>.svg` into `assets/icons/<id>.svg` in the subset
//! the SolidCraft UI kit's icon parser reads: paths and circles only, one opacity per element, every
//! colour one of the kit's icon colour roles. A colour that is not a role snaps to one and is listed
//! in the snap table the task prints: a coloured one (more chromatic than every neutral role) to
//! the accent ramp (`active-*`) of the nearest lightness, so every coloured part of an icon takes the
//! icon's accent and the set reads as one; a neutral one to the nearest neutral role.

use std::collections::BTreeMap;
use std::path::Path;

/// Largest input accepted (bytes) and most elements read.
const MAX_BYTES: usize = 1 << 20;
const MAX_ELEMENTS: usize = 4096;

/// Coordinates and opacities are written rounded to this many steps per unit (3 decimals).
const ROUND_STEPS: f64 = 1000.0;

/// SolidCraft's icon colour roles (`crates/color/inputs/palette.toml`, v0.57.0). `line` shares
/// ink's source (the kit's `currentColor`) and is not listed: masters never use currentColor.
const ROLES: [(&str, &str); 15] = [
    ("ink", "#34465b"),
    ("passive-1", "#e2e8ef"),
    ("passive-2", "#b8c3cf"),
    ("passive-3", "#8e9faf"),
    ("gap", "#ffffff"),
    ("guide", "#6f879c"),
    ("active-1", "#b9ddf8"),
    ("active-2", "#328bd3"),
    ("active-3", "#236ead"),
    ("component-orange-1", "#f1d2af"),
    ("component-orange-2", "#c06f00"),
    ("component-orange-3", "#a45000"),
    ("component-yellow-1", "#e5d99b"),
    ("component-yellow-2", "#a28200"),
    ("component-yellow-3", "#826700"),
];

pub fn run(root: &Path, args: &[&str]) -> Result<(), String> {
    let (from, only) = match args.split_first() {
        Some((&"--from", rest)) => rest.split_first().ok_or("--from needs the folder of exported artboards")?,
        _ => return Err("usage: cargo xtask icons --from DIR [ID…] (DIR holds the library's artboards exported as <id>.svg)".into()),
    };
    let from = root.join(from);
    let mut picked: Vec<String> = std::fs::read_dir(&from)
        .map_err(|e| format!("{}: {e}", from.display()))?
        .flatten()
        .filter_map(|e| e.file_name().to_str().and_then(|n| n.strip_suffix(".svg")).map(str::to_string))
        .filter(|id| only.is_empty() || only.contains(&id.as_str()))
        .collect();
    picked.sort();
    if picked.is_empty() {
        return Err(format!("no exported artboards to convert in {}", from.display()));
    }
    // (from colour, role) -> (role colour, distance, icons)
    let mut table: BTreeMap<(String, &str), (&str, f64, Vec<String>)> = BTreeMap::new();
    let (mut written, mut placeholders) = (0usize, 0usize);
    for id in &picked {
        let svg_path = from.join(format!("{id}.svg"));
        let svg = std::fs::read_to_string(&svg_path).map_err(|e| format!("{}: {e}", svg_path.display()))?;
        if is_placeholder(&svg).map_err(|e| format!("{id}: {e}"))? {
            placeholders += 1;
            continue;
        }
        written += 1;
        let master = master(&svg).map_err(|e| format!("{id}: {e}"))?;
        let out = root.join(format!("assets/icons/{id}.svg"));
        std::fs::write(&out, master.svg).map_err(|e| format!("{}: {e}", out.display()))?;
        for snap in master.snaps {
            let entry = table.entry((snap.from, snap.role)).or_insert((snap.to, snap.distance, Vec::new()));
            if !entry.2.contains(id) {
                entry.2.push(id.clone());
            }
        }
    }
    println!("icons: wrote {written} masters, skipped {placeholders} placeholders");
    for ((from, role), (to, distance, ids)) in &table {
        println!("  {from} -> {role} {to}  ΔE {distance:.3}  {}", ids.join(", "));
    }
    Ok(())
}

struct Master {
    svg: String,
    snaps: Vec<Snap>,
}

/// A colour moved onto a role: the source colour, the role, its colour and the OKLab distance.
struct Snap {
    from: String,
    role: &'static str,
    to: &'static str,
    distance: f64,
}

struct Tag {
    name: String,
    attrs: Vec<(String, String)>,
    closing: bool,
    selfclosing: bool,
}

impl Tag {
    fn get(&self, name: &str) -> Option<&str> {
        self.attrs.iter().find(|(k, _)| k == name).map(|(_, v)| v.as_str())
    }
    fn num(&self, name: &str, default: Option<f64>) -> Result<f64, String> {
        match self.get(name) {
            Some(v) => number(v),
            None => default.ok_or_else(|| format!("<{}> lacks {name}", self.name)),
        }
    }
}

fn number(v: &str) -> Result<f64, String> {
    v.trim().parse::<f64>().ok().filter(|x| x.is_finite()).ok_or_else(|| format!("`{v}` is not a number"))
}

fn fmt(x: f64) -> String {
    // `+ 0.0` turns -0 into 0.
    format!("{}", (x * ROUND_STEPS).round() / ROUND_STEPS + 0.0)
}

fn parse_tag(body: &str) -> Result<Tag, String> {
    let mut rest = body.trim();
    let closing = rest.starts_with('/');
    if closing {
        rest = rest[1..].trim_start();
    }
    let selfclosing = rest.ends_with('/');
    if selfclosing {
        rest = rest[..rest.len() - 1].trim_end();
    }
    let end = rest.find(char::is_whitespace).unwrap_or(rest.len());
    let name = rest[..end].to_string();
    if name.is_empty() {
        return Err("empty tag".into());
    }
    let mut rest = rest[end..].trim_start();
    let mut attrs = Vec::new();
    while !rest.is_empty() {
        let eq = rest.find('=').ok_or_else(|| format!("<{name}>: attribute without a value near `{rest}`"))?;
        let key = rest[..eq].trim().to_string();
        let after = rest[eq + 1..].trim_start();
        let after = after.strip_prefix('"').ok_or_else(|| format!("<{name}>: {key} is not double-quoted"))?;
        let close = after.find('"').ok_or_else(|| format!("<{name}>: {key} is not closed"))?;
        attrs.push((key, after[..close].to_string()));
        rest = after[close + 1..].trim_start();
    }
    Ok(Tag { name, attrs, closing, selfclosing })
}

/// Opacity or colour source of one drawing element.
struct Paint {
    fill: Option<String>,
    stroke: Option<String>,
    fill_opacity: f64,
    stroke_opacity: f64,
    opacity: f64,
}

struct Converter {
    out: Vec<String>,
    snaps: Vec<Snap>,
    stack: Vec<String>,
    clip: usize,
    mask: usize,
}

/// The SVG's tags in order, without the declaration, comments and the title with its text; at
/// most [`MAX_ELEMENTS`] opening tags.
fn tags(svg: &str) -> Result<Vec<Tag>, String> {
    let mut out = Vec::new();
    let mut rest = svg;
    let mut elements = 0usize;
    while let Some(lt) = rest.find('<') {
        rest = &rest[lt..];
        if let Some(r) = rest.strip_prefix("<?") {
            rest = r.split_once("?>").ok_or("unterminated <? ?>")?.1;
            continue;
        }
        if let Some(r) = rest.strip_prefix("<!--") {
            rest = r.split_once("-->").ok_or("unterminated comment")?.1;
            continue;
        }
        let (body, after) = rest[1..].split_once('>').ok_or("unterminated tag")?;
        rest = after;
        let tag = parse_tag(body)?;
        if tag.name == "title" {
            if !tag.closing && !tag.selfclosing {
                rest = rest.split_once("</title>").ok_or("unterminated <title>")?.1;
            }
            continue;
        }
        if !tag.closing {
            elements += 1;
            if elements > MAX_ELEMENTS {
                return Err(format!("more than {MAX_ELEMENTS} elements"));
            }
        }
        out.push(tag);
    }
    Ok(out)
}

/// The library marks an icon still to draw with one shape named `placeholder` (a dashed frame):
/// an artboard whose every shape bears that name is no master.
const PLACEHOLDER: &str = "placeholder";

/// Whether the artboard holds only placeholder shapes (and at least one).
fn is_placeholder(svg: &str) -> Result<bool, String> {
    let shapes: Vec<Tag> = tags(svg)?
        .into_iter()
        .filter(|t| !t.closing && matches!(t.name.as_str(), "path" | "circle" | "ellipse" | "rect" | "line" | "polyline" | "polygon"))
        .collect();
    Ok(!shapes.is_empty() && shapes.iter().all(|t| t.get("id") == Some(PLACEHOLDER)))
}

fn master(svg: &str) -> Result<Master, String> {
    if svg.len() > MAX_BYTES {
        return Err(format!("input is over {MAX_BYTES} bytes"));
    }
    let mut c = Converter { out: Vec::new(), snaps: Vec::new(), stack: Vec::new(), clip: 0, mask: 0 };
    let mut root_seen = false;
    for tag in tags(svg)? {
        if tag.closing {
            c.close(&tag.name)?;
            continue;
        }
        if tag.name == "svg" {
            if root_seen || !c.stack.is_empty() {
                return Err("nested <svg> is not supported".into());
            }
            if tag.get("viewBox").map(|v| v.split_whitespace().collect::<Vec<_>>()) != Some(vec!["0", "0", "64", "64"]) {
                return Err("viewBox must be 0 0 64 64".into());
            }
            root_seen = true;
            c.out.push("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 64 64\">".into());
            c.stack.push("svg".into());
            if tag.selfclosing {
                c.close("svg")?;
            }
            continue;
        }
        if !root_seen {
            return Err("content before <svg>".into());
        }
        c.element(&tag)?;
    }
    if !root_seen || !c.stack.is_empty() {
        return Err("the SVG is not closed".into());
    }
    let mut svg = c.out.join("\n");
    svg.push('\n');
    Ok(Master { svg, snaps: c.snaps })
}

impl Converter {
    fn line(&mut self, text: String) {
        self.out.push(format!("{}{text}", "  ".repeat(self.stack.len())));
    }

    fn close(&mut self, name: &str) -> Result<(), String> {
        if self.stack.pop().as_deref() != Some(name) {
            return Err(format!("</{name}> does not match an open element"));
        }
        match name {
            "clipPath" => self.clip -= 1,
            "mask" => self.mask -= 1,
            _ => {}
        }
        self.line(format!("</{name}>"));
        Ok(())
    }

    fn container(&mut self, tag: &Tag, keep: &[&str]) -> Result<(), String> {
        let mut text = format!("<{}", tag.name);
        for k in keep {
            if let Some(v) = tag.get(k) {
                text.push_str(&format!(" {k}=\"{v}\""));
            }
        }
        text.push('>');
        self.line(text);
        match tag.name.as_str() {
            "clipPath" => self.clip += 1,
            "mask" => self.mask += 1,
            _ => {}
        }
        self.stack.push(tag.name.clone());
        if tag.selfclosing {
            let name = tag.name.clone();
            self.close(&name)?;
        }
        Ok(())
    }

    fn element(&mut self, tag: &Tag) -> Result<(), String> {
        match tag.name.as_str() {
            "g" => self.container(tag, &["clip-path", "opacity"]),
            "defs" => self.container(tag, &[]),
            "clipPath" | "mask" => self.container(tag, &["id"]),
            "path" => {
                let d = tag.get("d").ok_or("<path> lacks d")?;
                if let Some(bad) = d.chars().find(|c| c.is_ascii_alphabetic() && !"MLCQAZ".contains(*c)) {
                    return Err(format!("path command `{bad}` is not supported (absolute M L C Q A Z only)"));
                }
                self.draw(tag, format!(" d=\"{d}\""), "path")
            }
            "circle" => {
                let geom = ["cx", "cy", "r"]
                    .iter()
                    .map(|k| tag.get(k).map(|v| format!(" {k}=\"{v}\"")).ok_or_else(|| format!("<circle> lacks {k}")))
                    .collect::<Result<String, _>>()?;
                self.draw(tag, geom, "circle")
            }
            "polygon" | "polyline" => {
                let nums = tag
                    .get("points")
                    .ok_or_else(|| format!("<{}> lacks points", tag.name))?
                    .split(|c: char| c.is_whitespace() || c == ',')
                    .filter(|s| !s.is_empty())
                    .map(number)
                    .collect::<Result<Vec<_>, _>>()?;
                if nums.len() < 4 || nums.len() % 2 != 0 {
                    return Err(format!("<{}> points are not x,y pairs", tag.name));
                }
                let mut d = String::new();
                for (i, p) in nums.chunks(2).enumerate() {
                    d.push_str(&format!("{}{} {}", if i == 0 { "M" } else { " L" }, fmt(p[0]), fmt(p[1])));
                }
                if tag.name == "polygon" {
                    d.push_str(" Z");
                }
                self.draw(tag, format!(" d=\"{d}\""), "path")
            }
            "line" => {
                let [x1, y1, x2, y2] = ["x1", "y1", "x2", "y2"].map(|k| tag.num(k, Some(0.0)));
                let d = format!("M{} {} L{} {}", fmt(x1?), fmt(y1?), fmt(x2?), fmt(y2?));
                self.draw(tag, format!(" d=\"{d}\""), "path")
            }
            "rect" => {
                for k in ["rx", "ry"] {
                    if tag.get(k).is_some() && tag.num(k, None)? != 0.0 {
                        return Err("rounded <rect> is not supported".into());
                    }
                }
                let (x, y) = (tag.num("x", Some(0.0))?, tag.num("y", Some(0.0))?);
                let (w, h) = (tag.num("width", None)?, tag.num("height", None)?);
                let d = format!("M{} {} L{} {} L{} {} L{} {} Z", fmt(x), fmt(y), fmt(x + w), fmt(y), fmt(x + w), fmt(y + h), fmt(x), fmt(y + h));
                self.draw(tag, format!(" d=\"{d}\""), "path")
            }
            "ellipse" => {
                let (cx, cy) = (tag.num("cx", Some(0.0))?, tag.num("cy", Some(0.0))?);
                let (rx, ry) = (tag.num("rx", None)?, tag.num("ry", None)?);
                let (l, r) = (fmt(cx - rx), fmt(cx + rx));
                let (rxs, rys, cys) = (fmt(rx), fmt(ry), fmt(cy));
                let d = format!("M{l} {cys} A{rxs} {rys} 0 1 0 {r} {cys} A{rxs} {rys} 0 1 0 {l} {cys} Z");
                self.draw(tag, format!(" d=\"{d}\""), "path")
            }
            other => Err(format!("element {other} is not supported")),
        }
    }

    /// Writes one drawing element, or two when fill and stroke differ in opacity.
    fn draw(&mut self, tag: &Tag, geom: String, kind: &str) -> Result<(), String> {
        let in_clip = self.clip > 0 || self.mask > 0;
        let opacity = |name: &str| tag.num(name, Some(1.0));
        let paint = Paint {
            fill: tag.get("fill").map(|v| self.colour(v)).transpose()?.flatten(),
            stroke: tag.get("stroke").map(|v| self.colour(v)).transpose()?.flatten(),
            fill_opacity: opacity("fill-opacity")?,
            stroke_opacity: opacity("stroke-opacity")?,
            opacity: opacity("opacity")?,
        };
        if tag.get("fill").is_none() && !in_clip {
            return Err(format!("<{}> has no fill (SVG paints it black, the kit not at all)", tag.name));
        }
        let given = |k: &str| tag.get(k).map(|v| format!(" {k}=\"{v}\"")).unwrap_or_default();
        let fill_attr = tag.get("fill").map(|_| format!(" fill=\"{}\"", paint.fill.as_deref().unwrap_or("none"))).unwrap_or_default();
        let stroke_attrs =
            paint.stroke.as_ref().map(|s| format!(" stroke=\"{s}\"{}{}", given("stroke-width"), given("stroke-dasharray"))).unwrap_or_default();
        let op = |o: f64| if o == 1.0 { String::new() } else { format!(" opacity=\"{}\"", fmt(o)) };
        let (fp, sp) = (paint.fill.is_some(), paint.stroke.is_some());
        if fp && sp && paint.fill_opacity != paint.stroke_opacity {
            self.line(format!("<{kind}{geom}{fill_attr}{}{}{}/>", given("fill-rule"), given("mask"), op(paint.opacity * paint.fill_opacity)));
            self.line(format!("<{kind}{geom} fill=\"none\"{stroke_attrs}{}{}/>", given("mask"), op(paint.opacity * paint.stroke_opacity)));
        } else {
            let o = if sp && !fp {
                paint.stroke_opacity
            } else if fp {
                paint.fill_opacity
            } else {
                1.0
            };
            self.line(format!("<{kind}{geom}{fill_attr}{stroke_attrs}{}{}{}/>", given("fill-rule"), given("mask"), op(paint.opacity * o)));
        }
        Ok(())
    }

    /// A paint value as a role colour (`None` for `none`), recording a snap when it moves.
    fn colour(&mut self, value: &str) -> Result<Option<String>, String> {
        let v = value.trim();
        if v == "none" {
            return Ok(None);
        }
        if (v == "white" || v == "black") && self.mask > 0 {
            return Ok(Some(v.to_string()));
        }
        let hex = normalise(v).ok_or_else(|| format!("paint `{v}` is not supported (hex colours, none; white and black inside a mask)"))?;
        if ROLES.iter().any(|(_, src)| *src == hex) {
            return Ok(Some(hex));
        }
        let lab = oklab(&hex);
        let coloured = chroma(lab) > neutral_chroma();
        let (role, to, distance) = ROLES
            .into_iter()
            .filter(|(name, _)| if coloured { name.starts_with("active-") } else { !name.starts_with("active-") && !name.starts_with("component-") })
            .map(|(name, src)| (name, src, if coloured { (lab[0] - oklab(src)[0]).abs() } else { lab_distance(lab, oklab(src)) }))
            .fold(None, |best: Option<(&'static str, &'static str, f64)>, c| match best {
                Some(b) if b.2 <= c.2 => Some(b),
                _ => Some(c),
            })
            .ok_or("no colour roles")?;
        let limit = snap_limit();
        if !coloured && distance > limit {
            return Err(format!("colour {hex} is ΔE {distance:.3} from the nearest role ({role}); the palette's widest spacing is {limit:.3}"));
        }
        self.snaps.push(Snap { from: hex, role, to, distance });
        Ok(Some(to.to_string()))
    }
}

/// `#rgb` or `#rrggbb` as lower-case `#rrggbb`.
fn normalise(v: &str) -> Option<String> {
    let h = v.strip_prefix('#')?;
    if !h.chars().all(|c| c.is_ascii_hexdigit()) {
        return None;
    }
    match h.len() {
        3 => Some(format!("#{}", h.chars().flat_map(|c| [c, c]).collect::<String>().to_ascii_lowercase())),
        6 => Some(format!("#{}", h.to_ascii_lowercase())),
        _ => None,
    }
}

fn lab_distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// `#rrggbb` in OKLab: sRGB to linear, then Björn Ottosson, "A perceptual color space for image
/// processing" (2020). Input that is not `#rrggbb` gives black.
fn oklab(hex: &str) -> [f64; 3] {
    let channel = |i: usize| {
        let v = hex.get(1 + 2 * i..3 + 2 * i).and_then(|s| u8::from_str_radix(s, 16).ok()).map_or(0.0, |b| f64::from(b) / 255.0);
        if v <= 0.04045 { v / 12.92 } else { ((v + 0.055) / 1.055).powf(2.4) }
    };
    let (r, g, b) = (channel(0), channel(1), channel(2));
    let l = (0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b).cbrt();
    let m = (0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b).cbrt();
    let s = (0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b).cbrt();
    [
        0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
        1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
        0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s,
    ]
}

/// The palette's widest spacing: the largest distance from a role to its nearest other role. A
/// colour farther than that from every role is not near any role.
/// OKLab chroma (distance from the grey axis).
fn chroma(lab: [f64; 3]) -> f64 {
    lab[1].hypot(lab[2])
}

/// The most chromatic neutral role (the greys, ink, guide and the gap): a colour above it is coloured.
fn neutral_chroma() -> f64 {
    ROLES
        .iter()
        .filter(|(name, _)| !name.starts_with("active-") && !name.starts_with("component-"))
        .map(|(_, src)| chroma(oklab(src)))
        .fold(0.0, f64::max)
}

fn snap_limit() -> f64 {
    ROLES
        .iter()
        .enumerate()
        .map(|(i, (_, a))| {
            ROLES.iter().enumerate().filter(|(j, _)| *j != i).map(|(_, (_, b))| lab_distance(oklab(a), oklab(b))).fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wrap(body: &str) -> String {
        format!(
            "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"64\" height=\"64\" viewBox=\"0 0 64 64\">\n<title>t</title>\n{body}\n</svg>"
        )
    }

    fn ok(body: &str) -> Master {
        master(&wrap(body)).unwrap_or_else(|e| panic!("{e}"))
    }

    /// An artboard holding only its placeholder frame is skipped; one with drawn art beside it is not.
    #[test]
    fn placeholders_are_not_masters() {
        let frame = r##"<path id="placeholder" d="M12 6 L52 6 Z" fill="none" stroke="#9aa2ae" stroke-dasharray="4 3"/>"##;
        assert!(is_placeholder(&wrap(frame)).unwrap());
        assert!(!is_placeholder(&wrap(&format!(r##"{frame}<circle cx="32" cy="32" r="4" fill="#236ead"/>"##))).unwrap());
        assert!(!is_placeholder(&wrap(r##"<circle cx="32" cy="32" r="4" fill="#236ead"/>"##)).unwrap());
        assert!(!is_placeholder(&wrap("")).unwrap(), "an empty artboard is no placeholder");
    }

    #[test]
    fn shapes_become_paths() {
        let m = ok(r##"<g id="a" data-name="A">
<polygon points="0,0 10,0 10,10" fill="#e2e8ef"/>
<polyline points="0,0 5,5" fill="#e2e8ef"/>
<line x1="1" y1="2" x2="3" y2="4" fill="none" stroke="#34465b"/>
<rect x="1" y="2" width="3" height="4" fill="#e2e8ef"/>
<ellipse cx="32" cy="12" rx="10" ry="5" fill="#e2e8ef"/>
<circle cx="5" cy="6" r="2" fill="#e2e8ef"/></g>"##);
        for bad in ["<polygon", "<polyline", "<line", "<rect", "<ellipse"] {
            assert!(!m.svg.contains(bad), "{bad}\n{}", m.svg);
        }
        for d in ["M0 0 L10 0 L10 10 Z", "M0 0 L5 5\"", "M1 2 L3 4", "M1 2 L4 2 L4 6 L1 6 Z", "M22 12 A10 5 0 1 0 42 12 A10 5 0 1 0 22 12 Z"] {
            assert!(m.svg.contains(&format!("d=\"{d}")), "{d}\n{}", m.svg);
        }
        assert!(m.svg.contains("<circle cx=\"5\" cy=\"6\" r=\"2\""), "{}", m.svg);
    }

    #[test]
    fn different_fill_and_stroke_opacity_split() {
        let m =
            ok(r##"<polygon points="0,0 1,0 1,1" fill="#e2e8ef" fill-opacity="0.55" stroke="#34465b" stroke-opacity="0.45" stroke-width="1.5"/>"##);
        let paths: Vec<&str> = m.svg.lines().filter(|l| l.contains("<path")).collect();
        assert_eq!(paths.len(), 2, "{}", m.svg);
        assert!(paths[0].contains("fill=\"#e2e8ef\"") && paths[0].contains("opacity=\"0.55\"") && !paths[0].contains("stroke"));
        assert!(paths[1].contains("fill=\"none\"") && paths[1].contains("stroke=\"#34465b\"") && paths[1].contains("opacity=\"0.45\""));
        let m = ok(r##"<polygon points="0,0 1,0 1,1" fill="#e2e8ef" fill-opacity="0.5" stroke="#34465b" stroke-opacity="0.5" stroke-width="1.5"/>"##);
        assert_eq!(m.svg.matches("<path").count(), 1);
        assert!(m.svg.contains("opacity=\"0.5\""));
        let m = ok(r##"<polygon points="0,0 1,0 1,1" fill="#e2e8ef" fill-opacity="0.5" opacity="0.5"/>"##);
        assert!(m.svg.contains("opacity=\"0.25\""), "{}", m.svg);
    }

    #[test]
    fn colours_snap_to_the_accent_or_the_nearest_neutral() {
        let m = ok(r##"<circle cx="1" cy="1" r="1" fill="#3D74B8"/>"##);
        assert!(m.svg.contains("fill=\"#236ead\""));
        assert_eq!((m.snaps.len(), m.snaps[0].role), (1, "active-3"));
        // Coloured paints of any hue take the accent ramp, by lightness: an orange, a green.
        for (hex, role) in [("#f7931e", "active-1"), ("#22b573", "active-2"), ("#008245", "active-3"), ("#a9c8ea", "active-1")] {
            let m = ok(&format!(r#"<circle cx="1" cy="1" r="1" fill="{hex}"/>"#));
            assert_eq!(m.snaps.first().map(|s| s.role), Some(role), "{hex}");
        }
        // A pale blue-grey is neutral: the nearest neutral role.
        let m = ok(r##"<circle cx="1" cy="1" r="1" fill="#d6e6f7"/>"##);
        assert_eq!(m.snaps.first().map(|s| s.role), Some("passive-1"));
        let m = ok(r##"<circle cx="1" cy="1" r="1" fill="#34465b"/>"##);
        assert!(m.svg.contains("#34465b") && m.snaps.is_empty());
        let m = ok(r##"<circle cx="1" cy="1" r="1" fill="#fff"/>"##);
        assert!(m.svg.contains("#ffffff") && m.snaps.is_empty());
    }

    #[test]
    fn foreign_paints_are_refused() {
        assert!(master(&wrap(r##"<circle cx="1" cy="1" r="1" fill="currentColor"/>"##)).is_err());
        assert!(master(&wrap(r##"<circle cx="1" cy="1" r="1" fill="white"/>"##)).is_err());
        assert!(master(&wrap(r##"<mask id="m"><circle cx="1" cy="1" r="1" fill="white"/></mask>"##)).is_ok());
    }

    #[test]
    fn the_snap_limit_is_the_palette_spacing() {
        let d = lab_distance;
        assert!((snap_limit() - d(oklab("#34465b"), oklab("#236ead"))).abs() < 1e-12);
        for (_, hex) in ROLES {
            assert_eq!(d(oklab(hex), oklab(hex)), 0.0);
        }
    }

    #[test]
    fn unsupported_input_is_refused() {
        assert!(master(&wrap("<text>a</text>")).is_err());
        assert!(master(&wrap(r##"<path d="m0 0 l1 1" fill="#fff"/>"##)).is_err());
        assert!(master("<svg viewBox=\"0 0 24 24\"></svg>").is_err());
        assert!(master(&wrap(r##"<path d="M0 0 L1 1"/>"##)).is_err());
        assert!(master(&wrap(r##"<clipPath id="c"><path d="M0 0 L1 1"/></clipPath>"##)).is_ok());
    }

    #[test]
    fn title_and_declaration_are_dropped() {
        let m = ok(r##"<g id="x" data-name="X"><path d="M0 0 L1 1" fill="none" stroke="#34465b" stroke-linecap="round"/></g>"##);
        for bad in ["<?xml", "<title", "data-name", "stroke-linecap"] {
            assert!(!m.svg.contains(bad), "{bad}\n{}", m.svg);
        }
    }
}
