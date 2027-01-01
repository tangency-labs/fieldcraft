//! Interface localization (`en` / `fr` / `he` / `ko`) and BCP 47 / legacy `iw` tag normalization.
//!
//! `egui 0.37` and `solidcraft-ui-text` handle visual UAX #9 BiDi line formatting inside
//! `Catalog::shown()`, so `locales/he.json` stores logical Hebrew text.

/// Preference value that follows the operating system or browser language.
pub const SYSTEM: &str = solidcraft_ui_text::SYSTEM;
/// English catalog id (fallback).
pub const ENGLISH: &str = "en";
/// French catalog id (`Français`).
pub const FRENCH: &str = "fr";
/// Hebrew catalog id (`עברית`, right-to-left).
pub const HEBREW: &str = "he";
/// Korean catalog id (`한국어`). Desktop only: no embedded face draws Hangul, so it comes from the
/// installed fonts (`fonts`), which the browser build does not read.
pub const KOREAN: &str = "ko";

/// The catalogues this build offers, in the order Settings lists them.
#[cfg(not(target_arch = "wasm32"))]
const LANGUAGES: &[&str] = &[ENGLISH, FRENCH, HEBREW, KOREAN];
#[cfg(target_arch = "wasm32")]
const LANGUAGES: &[&str] = &[ENGLISH, FRENCH, HEBREW];

/// A selectable language entry for Settings.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LanguageChoice {
    pub pref: &'static str,
    pub label: String,
}

/// Strip POSIX encoding/modifier suffixes, normalize separators to `-`, lowercase, reject `x-*`
/// private-use tags, and map legacy ISO 639-1 `iw` primary subtags to `he`.
pub fn normalize_language_tag(tag: &str) -> String {
    let base = tag.trim().split(['.', '@']).next().unwrap_or_default().replace('_', "-").to_ascii_lowercase();
    let mut parts = base.split('-').filter(|part| !part.is_empty());
    let Some(primary) = parts.next() else {
        return String::new();
    };
    if primary == "x" {
        return String::new();
    }
    let normalized_primary = if primary == "iw" { HEBREW } else { primary };
    let mut out = String::from(normalized_primary);
    for part in parts {
        out.push('-');
        out.push_str(part);
    }
    out
}

/// Normalize and validate a saved or requested language preference: `system`, or a tag whose
/// language is one of [`LANGUAGES`] (`iw` is read as `he`).
pub fn validate_preference(pref: &str) -> Result<String, String> {
    let trimmed = pref.trim();
    if trimmed.eq_ignore_ascii_case(SYSTEM) {
        return Ok(SYSTEM.into());
    }
    let normalized = normalize_language_tag(trimmed);
    let primary = normalized.split('-').next().unwrap_or_default();
    installed(primary).map(Into::into).ok_or_else(|| format!("unknown language {pref:?} (expected system, {})", LANGUAGES.join(", ")))
}

/// Resolve a stored/requested preference ([`validate_preference`]) to an installed catalog id.
pub fn resolve_preference(pref: &str) -> &'static str {
    match validate_preference(pref).as_deref() {
        Ok(SYSTEM) => solidcraft_ui_text::system_language(),
        Ok(id) => installed(id).unwrap_or(ENGLISH),
        Err(_) => ENGLISH,
    }
}

/// The catalogue id of [`LANGUAGES`] that is `id`.
fn installed(id: &str) -> Option<&'static str> {
    LANGUAGES.iter().copied().find(|l| *l == id)
}

/// Install the catalogs and enter a scoped thread-local locale for `pref`.
pub fn scope(pref: &str) -> solidcraft_ui_text::LanguageScope {
    crate::theme::install_look();
    solidcraft_ui_text::scope(resolve_preference(pref))
}

/// Language options shown in Settings: the system's, then each catalogue's own name.
pub fn selectable_languages() -> Vec<LanguageChoice> {
    LANGUAGES.iter().copied().fold(
        vec![LanguageChoice { pref: SYSTEM, label: solidcraft_ui_text::tr("settings.language_system").to_owned() }],
        |mut choices, id| {
            choices.push(LanguageChoice { pref: id, label: solidcraft_ui_text::Locale::for_language(id).display_name().into_owned() });
            choices
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn placeholder_names(text: &str) -> Vec<String> {
        let mut names = Vec::new();
        let mut rest = text;
        while let Some((_, after)) = rest.split_once('{') {
            let Some((name, tail)) = after.split_once('}') else {
                break;
            };
            names.push(name.to_owned());
            rest = tail;
        }
        names.sort();
        names
    }

    #[test]
    fn legacy_iw_normalization() {
        assert_eq!(normalize_language_tag("iw"), "he");
        assert_eq!(normalize_language_tag("iw-IL"), "he-il");
        assert_eq!(normalize_language_tag("iw_IL.UTF-8"), "he-il");
        assert_eq!(normalize_language_tag("he_IL@euro"), "he-il");
        assert_eq!(normalize_language_tag("x-he"), "");

        assert_eq!(validate_preference("system"), Ok("system".into()));
        assert_eq!(validate_preference("en-US"), Ok("en".into()));
        assert_eq!(validate_preference("he-IL"), Ok("he".into()));
        assert_eq!(validate_preference("iw_IL.UTF-8"), Ok("he".into()));
        assert!(validate_preference("x-he").is_err());
        assert!(validate_preference("xx").is_err());
    }

    /// Messages that hold a product name, the same in every language.
    const NAMES: &[&str] = &["settings.group_app", "settings.updates_skipped_version", "links.discord_label", "links.discord_name"];

    /// The catalogue installed for `id` carries every English message of FieldCraft's own
    /// (`locales/en.json` and the `workspace.*` ones), non-empty, with English's placeholders, and
    /// translated except for [`NAMES`] and the words the language spells as English does
    /// (`same_as_english`). The kit's shared messages are the kit's to translate; those FieldCraft
    /// shows are checked in `theme::tests::the_appearance_pages_words_are_in_every_language`.
    fn assert_catalog_covers_english(id: &str, same_as_english: &[&str]) {
        crate::theme::install_look();
        let catalog = solidcraft_ui_text::Locale::for_language(id).catalog();
        assert_eq!(catalog.id, id, "no catalogue is installed for {id}");
        let messages: solidcraft_ui_text::Messages =
            serde_json::from_str(catalog.source).unwrap_or_else(|e| panic!("locales/{id}.json is not a catalogue: {e}"));

        let own: solidcraft_ui_text::Messages = serde_json::from_str(include_str!("../locales/en.json")).expect("en.json is JSON");
        let shared: solidcraft_ui_text::Messages =
            serde_json::from_str(solidcraft_ui_text::SHARED_ENGLISH).expect("the kit's shared English is JSON");
        let (mut english, mut missing) = (0, Vec::new());
        solidcraft_ui_text::each_english_message(|key, en_val| {
            if shared.contains_key(key) && !own.contains_key(key) {
                return;
            }
            english += 1;
            let Some(value) = messages.get(key) else {
                missing.push(key.to_owned());
                return;
            };
            assert!(!value.trim().is_empty(), "{key} has an empty translation in locales/{id}.json");
            assert_eq!(placeholder_names(en_val), placeholder_names(value), "placeholder mismatch for {key} in locales/{id}.json");
            if !NAMES.contains(&key) && !same_as_english.contains(&key) {
                assert_ne!(en_val, value, "{key} was left untranslated in locales/{id}.json");
            }
        });
        assert!(english > 0, "no English messages are installed");
        assert!(missing.is_empty(), "missing translations in locales/{id}.json: {missing:?}");
    }

    #[test]
    fn hebrew_catalog_covers_all_english_and_workspace_keys() {
        assert_catalog_covers_english(HEBREW, &[]);
    }

    #[test]
    fn french_catalog_covers_all_english_and_workspace_keys() {
        assert_catalog_covers_english(
            FRENCH,
            &[
                "ui.calendar.weekday_6",
                "ui.navigation",
                "ui.ok",
                "settings.nav.action",
                "settings.navigation",
                "settings.mouse3d_zoom",
                "settings.mouse3d_zoom_axis",
            ],
        );
    }

    #[test]
    fn scoped_french_translation() {
        assert_eq!(resolve_preference("fr-CA"), "fr");
        let _guard = scope("fr");
        assert_eq!(solidcraft_ui_text::language(), "fr");
        assert_eq!(solidcraft_ui_text::tr("settings.title"), "Paramètres");
        assert_eq!(solidcraft_ui_text::tr("settings.language"), "Langue");
        assert_eq!(solidcraft_ui_text::tr("workspace.mesh.about"), "Ouvrir la géométrie et la mailler");
        let formatted = solidcraft_ui_text::format("search.no_match", &[("query", "maillage")]);
        assert_eq!(formatted, "Aucune commande ne correspond à «\u{a0}maillage\u{a0}»");
    }

    #[test]
    fn korean_catalog_covers_all_english_and_workspace_keys() {
        assert_catalog_covers_english(KOREAN, &[]);
    }

    #[test]
    fn scoped_korean_translation() {
        assert_eq!(resolve_preference("ko_KR.UTF-8"), "ko");
        let _guard = scope("ko");
        assert_eq!(solidcraft_ui_text::language(), "ko");
        assert_eq!(solidcraft_ui_text::tr("settings.title"), "설정");
        assert_eq!(solidcraft_ui_text::tr("workspace.mesh.about"), "형상을 열고 메시를 만듭니다");
        assert_eq!(solidcraft_ui_text::format("ui.details_show_all", &[("count", "7")]), "7개 모두 표시");
    }

    /// Korean particles change with the sound before them (은/는, 을/를, 로/으로), which a value put
    /// in a message does not tell: no Korean message has one right after a placeholder.
    #[test]
    fn korean_messages_put_no_particle_after_a_placeholder() {
        let messages: solidcraft_ui_text::Messages = serde_json::from_str(include_str!("../locales/ko.json")).expect("valid ko.json");
        for (key, text) in &messages {
            for after in text.split('}').skip(1) {
                let word: String = after.chars().take_while(|c| ('가'..='힣').contains(c)).collect();
                assert!(!["은", "는", "이", "가", "을", "를", "와", "과", "로", "으로"].contains(&word.as_str()), "{key}: {text}");
            }
        }
    }

    #[test]
    fn scoped_hebrew_translation() {
        crate::theme::install_look();
        assert_eq!(resolve_preference("iw-IL"), "he");
        {
            let _guard = scope("iw");
            assert_eq!(solidcraft_ui_text::language(), "he");
            assert_ne!(solidcraft_ui_text::tr("settings.title"), "Settings");
            assert_ne!(solidcraft_ui_text::tr("settings.language"), "Language");
            assert_ne!(solidcraft_ui_text::tr("workspace.mesh.about"), "Open geometry and mesh it");
            let formatted = solidcraft_ui_text::format("settings.updates_skipped_version", &[("version", "0.8.1")]);
            assert!(formatted.contains("0.8.1") && formatted.contains("FieldCraft"), "got {formatted:?}");
            let labels: Vec<(&str, String)> = selectable_languages().into_iter().map(|c| (c.pref, c.label)).collect();
            assert_eq!(labels.iter().map(|(p, _)| *p).collect::<Vec<_>>(), [SYSTEM, ENGLISH, FRENCH, HEBREW, KOREAN]);
            assert_eq!(labels[1].1, "English");
            assert_eq!(labels[2].1, "Français");
            assert_eq!(labels[3].1, "עברית");
            assert_eq!(labels[4].1, "한국어");
        }
    }
}
