//! GeoJSON 细胞边界。逐个要素解析，不把整个文件读进内存。

use std::fmt;
use std::path::Path;

use anyhow::Result;
use isov_core::lang::tr;
use isov_core::{Affine, Polygon, Progress, SegmentationWriter};
use serde::Deserialize;
use serde::de::{DeserializeSeed, Deserializer, IgnoredAny, MapAccess, SeqAccess, Visitor};
use serde_json::Value;

use crate::table::open_text;

#[derive(Deserialize)]
struct Feature {
    #[serde(default)]
    id: Value,
    #[serde(default)]
    properties: Option<serde_json::Map<String, Value>>,
    geometry: Option<Geometry>,
}

type Ring = Vec<Vec<f64>>;

#[derive(Deserialize)]
#[serde(tag = "type", content = "coordinates")]
enum Geometry {
    Polygon(Vec<Ring>),
    MultiPolygon(Vec<Vec<Ring>>),
    #[serde(other, deserialize_with = "ignore")]
    Other,
}

fn ignore<'de, D: Deserializer<'de>>(d: D) -> Result<(), D::Error> {
    IgnoredAny::deserialize(d).map(|_| ())
}

struct Sink<'a> {
    out: &'a mut SegmentationWriter,
    to_um: Affine,
    seen: u64,
    progress: &'a Progress,
}

impl Sink<'_> {
    fn add(&mut self, f: Feature) -> Result<()> {
        self.seen += 1;
        let text = |v: &Value| match v {
            Value::String(s) => Some(s.clone()),
            Value::Number(n) => Some(n.to_string()),
            _ => None,
        };
        let id = f
            .properties
            .as_ref()
            .and_then(|p| ["cell_id", "id", "label"].iter().find_map(|k| p.get(*k).and_then(text)))
            .or_else(|| text(&f.id))
            .unwrap_or_else(|| self.seen.to_string());
        let parts = match f.geometry {
            Some(Geometry::Polygon(p)) => vec![p],
            Some(Geometry::MultiPolygon(m)) => m,
            _ => Vec::new(),
        };
        // 每个部分只取外环；同一细胞的多个碎片分别画出来。
        for ring in parts.into_iter().filter_map(|p| p.into_iter().next()) {
            let points = ring
                .iter()
                .filter(|p| p.len() >= 2)
                .map(|p| self.to_um.apply(p[0], p[1]).map(|v| v as f32))
                .collect();
            self.out.push(Polygon { id: id.clone(), points });
        }
        if self.seen.is_multiple_of(10_000) {
            self.progress.report(tr("读取细胞边界", "Reading cell boundaries"), 0.5)?;
        }
        Ok(())
    }
}

struct Features<'a, 'b>(&'a mut Sink<'b>);

impl<'de> DeserializeSeed<'de> for Features<'_, '_> {
    type Value = ();
    fn deserialize<D: Deserializer<'de>>(self, d: D) -> Result<(), D::Error> {
        d.deserialize_any(self)
    }
}

impl<'de> Visitor<'de> for Features<'_, '_> {
    type Value = ();

    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("a GeoJSON FeatureCollection or an array of features")
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<(), A::Error> {
        while let Some(f) = seq.next_element::<Feature>()? {
            self.0.add(f).map_err(serde::de::Error::custom)?;
        }
        Ok(())
    }

    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<(), A::Error> {
        while let Some(key) = map.next_key::<String>()? {
            if key == "features" {
                map.next_value_seed(Features(self.0))?;
            } else {
                map.next_value::<IgnoredAny>()?;
            }
        }
        Ok(())
    }
}

pub fn import_geojson(path: &Path, to_um: Affine, out: &mut SegmentationWriter, progress: &Progress) -> Result<()> {
    let text = open_text(path)?;
    let mut sink = Sink { out, to_um, seen: 0, progress };
    let mut de = serde_json::Deserializer::from_reader(text.reader);
    Features(&mut sink).deserialize(&mut de)?;
    Ok(())
}
