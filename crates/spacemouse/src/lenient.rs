//! Tolerant deserialisation: one bad value falls back to its field's default instead of failing
//! the whole document.
//!
//! [`Lenient`] wraps a scalar (number, bool or unit enum) and [`LenientMap`] a nested struct. Each
//! reads whatever value is present with `deserialize_any`, so a wrong type, `null`, an unknown
//! enum name or a list where a struct belongs is consumed in full (nested lists and maps are
//! skipped with [`IgnoredAny`]) and comes back as `None`; the caller then uses the field's
//! default. Only a broken document (a syntax error) still fails. `null` is also how `serde_json`
//! writes a non-finite `f64`, so settings holding NaN or infinity survive their own round trip and
//! read back as the defaults.
//!
//! This needs a self-describing format (JSON, RON, TOML, ...), which is what preferences files are.

use serde::de::value::{Error as ValueError, MapAccessDeserializer, StrDeserializer};
use serde::de::{Deserialize, Deserializer, IgnoredAny, IntoDeserializer, MapAccess, SeqAccess, Visitor};
use std::fmt;
use std::marker::PhantomData;

/// A scalar value as it was found in the input.
pub(crate) enum Seen {
    Num(f64),
    Bool(bool),
    Str(String),
    /// Null, a list, a map, bytes: never a valid scalar setting.
    Other,
}

/// Turns what was found into a value of this type, or `None` when it does not fit.
pub(crate) trait FromSeen: Sized {
    fn from_seen(seen: Seen) -> Option<Self>;
}

impl FromSeen for f64 {
    fn from_seen(seen: Seen) -> Option<Self> {
        match seen {
            Seen::Num(x) => Some(x),
            _ => None,
        }
    }
}

impl FromSeen for bool {
    fn from_seen(seen: Seen) -> Option<Self> {
        match seen {
            Seen::Bool(b) => Some(b),
            _ => None,
        }
    }
}

/// Unit enums: the name must be a known variant (as the derived `Deserialize` spells it).
macro_rules! from_seen_by_name {
    ($($t:ty),*) => {$(
        impl $crate::lenient::FromSeen for $t {
            fn from_seen(seen: $crate::lenient::Seen) -> Option<Self> {
                match seen {
                    $crate::lenient::Seen::Str(s) => $crate::lenient::by_name(&s),
                    _ => None,
                }
            }
        }
    )*};
}
pub(crate) use from_seen_by_name;

/// Deserialises a unit enum from its name, `None` for an unknown name.
pub(crate) fn by_name<'a, T: Deserialize<'a>>(name: &'a str) -> Option<T> {
    let d: StrDeserializer<'a, ValueError> = name.into_deserializer();
    T::deserialize(d).ok()
}

fn drain_seq<'de, A: SeqAccess<'de>>(mut seq: A) -> Result<(), A::Error> {
    while seq.next_element::<IgnoredAny>()?.is_some() {}
    Ok(())
}

fn drain_map<'de, A: MapAccess<'de>>(mut map: A) -> Result<(), A::Error> {
    while map.next_entry::<IgnoredAny, IgnoredAny>()?.is_some() {}
    Ok(())
}

struct SeenVisitor;

impl<'de> Visitor<'de> for SeenVisitor {
    type Value = Seen;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("any value")
    }

    fn visit_bool<E>(self, v: bool) -> Result<Seen, E> {
        Ok(Seen::Bool(v))
    }

    fn visit_i64<E>(self, v: i64) -> Result<Seen, E> {
        // Precision loss above 2^53 is irrelevant: every numeric setting is clamped far below.
        #[allow(clippy::cast_precision_loss)]
        Ok(Seen::Num(v as f64))
    }

    fn visit_u64<E>(self, v: u64) -> Result<Seen, E> {
        #[allow(clippy::cast_precision_loss)]
        Ok(Seen::Num(v as f64))
    }

    fn visit_f64<E>(self, v: f64) -> Result<Seen, E> {
        Ok(Seen::Num(v))
    }

    fn visit_str<E>(self, v: &str) -> Result<Seen, E> {
        Ok(Seen::Str(v.to_owned()))
    }

    fn visit_bytes<E>(self, _: &[u8]) -> Result<Seen, E> {
        Ok(Seen::Other)
    }

    fn visit_none<E>(self) -> Result<Seen, E> {
        Ok(Seen::Other)
    }

    fn visit_unit<E>(self) -> Result<Seen, E> {
        Ok(Seen::Other)
    }

    fn visit_some<D: Deserializer<'de>>(self, d: D) -> Result<Seen, D::Error> {
        d.deserialize_any(self)
    }

    fn visit_newtype_struct<D: Deserializer<'de>>(self, d: D) -> Result<Seen, D::Error> {
        d.deserialize_any(self)
    }

    fn visit_seq<A: SeqAccess<'de>>(self, seq: A) -> Result<Seen, A::Error> {
        drain_seq(seq).map(|()| Seen::Other)
    }

    fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Seen, A::Error> {
        drain_map(map).map(|()| Seen::Other)
    }
}

/// A scalar setting that reads as `None` when the value present is unusable.
pub(crate) struct Lenient<T>(pub(crate) Option<T>);

impl<T> Default for Lenient<T> {
    fn default() -> Self {
        Lenient(None)
    }
}

impl<'de, T: FromSeen> Deserialize<'de> for Lenient<T> {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        d.deserialize_any(SeenVisitor).map(|seen| Lenient(T::from_seen(seen)))
    }
}

/// A nested settings struct that reads as `None` when the value present is not a map. Inside a
/// map, the struct's own (tolerant) `Deserialize` handles each field.
pub(crate) struct LenientMap<T>(pub(crate) Option<T>);

impl<T> Default for LenientMap<T> {
    fn default() -> Self {
        LenientMap(None)
    }
}

struct MapVisitor<T>(PhantomData<T>);

impl<'de, T: Deserialize<'de>> Visitor<'de> for MapVisitor<T> {
    type Value = Option<T>;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("any value")
    }

    fn visit_bool<E>(self, _: bool) -> Result<Option<T>, E> {
        Ok(None)
    }

    fn visit_i64<E>(self, _: i64) -> Result<Option<T>, E> {
        Ok(None)
    }

    fn visit_u64<E>(self, _: u64) -> Result<Option<T>, E> {
        Ok(None)
    }

    fn visit_f64<E>(self, _: f64) -> Result<Option<T>, E> {
        Ok(None)
    }

    fn visit_str<E>(self, _: &str) -> Result<Option<T>, E> {
        Ok(None)
    }

    fn visit_bytes<E>(self, _: &[u8]) -> Result<Option<T>, E> {
        Ok(None)
    }

    fn visit_none<E>(self) -> Result<Option<T>, E> {
        Ok(None)
    }

    fn visit_unit<E>(self) -> Result<Option<T>, E> {
        Ok(None)
    }

    fn visit_some<D: Deserializer<'de>>(self, d: D) -> Result<Option<T>, D::Error> {
        d.deserialize_any(self)
    }

    fn visit_newtype_struct<D: Deserializer<'de>>(self, d: D) -> Result<Option<T>, D::Error> {
        d.deserialize_any(self)
    }

    fn visit_seq<A: SeqAccess<'de>>(self, seq: A) -> Result<Option<T>, A::Error> {
        drain_seq(seq).map(|()| None)
    }

    fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Option<T>, A::Error> {
        T::deserialize(MapAccessDeserializer::new(map)).map(Some)
    }
}

impl<'de, T: Deserialize<'de>> Deserialize<'de> for LenientMap<T> {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        d.deserialize_any(MapVisitor(PhantomData)).map(LenientMap)
    }
}
