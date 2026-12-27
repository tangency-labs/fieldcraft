//! Rebuild the quadrant recipes in tests/oracle/mag-energy-{coax,cylinder,sphere}.
#![forbid(unsafe_code)]
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]

use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    f64::consts::PI,
    io::{self, Write},
};

const R: f64 = 0.01;
const B: f64 = 0.9;
const MU: f64 = 4.0 * PI * 1e-7;

// [cos(jπ/64), sin(jπ/64)] from the original study, with exact axis endpoints.
// Tabulate once because platform trig libraries differ in the last bit.
// Every coarser grid uses a subset of these directions.
const DIRECTIONS: [[f64; 2]; 33] = [
    [1.0, 0.0],
    [0.9987954562051724, 0.049067674327418015],
    [0.9951847266721969, 0.0980171403295606],
    [0.989176509964781, 0.14673047445536175],
    [0.9807852804032304, 0.19509032201612825],
    [0.970031253194544, 0.24298017990326387],
    [0.9569403357322088, 0.29028467725446233],
    [0.9415440651830208, 0.33688985339222005],
    [0.9238795325112867, 0.3826834323650898],
    [0.9039892931234433, 0.4275550934302821],
    [0.881921264348355, 0.47139673682599764],
    [0.8577286100002721, 0.5141027441932217],
    [0.8314696123025452, 0.5555702330196022],
    [0.8032075314806449, 0.5956993044924334],
    [0.773010453362737, 0.6343932841636455],
    [0.7409511253549592, 0.6715589548470183],
    [std::f64::consts::FRAC_1_SQRT_2, 0.7071067811865475],
    [0.6715589548470183, 0.7409511253549591],
    [0.6343932841636455, 0.773010453362737],
    [0.5956993044924335, 0.8032075314806448],
    [0.5555702330196023, 0.8314696123025452],
    [0.5141027441932217, 0.8577286100002721],
    [0.4713967368259978, 0.8819212643483549],
    [0.4275550934302822, 0.9039892931234433],
    [0.38268343236508984, 0.9238795325112867],
    [0.33688985339222005, 0.9415440651830208],
    [0.29028467725446233, 0.9569403357322088],
    [0.24298017990326398, 0.970031253194544],
    [0.19509032201612833, 0.9807852804032304],
    [0.14673047445536175, 0.989176509964781],
    [0.09801714032956077, 0.9951847266721968],
    [0.049067674327418126, 0.9987954562051724],
    [0.0, 1.0],
];

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let usage = "usage: magnetic_energy <coax|cylinder|sphere> <2|4|8|16>";
    let [case, grid] = args.as_slice() else { return Err(usage.into()) };
    let n = grid.parse::<usize>()?;
    if !matches!(case.as_str(), "coax" | "cylinder" | "sphere") || !matches!(n, 2 | 4 | 8 | 16) {
        return Err(usage.into());
    }
    io::stdout().lock().write_all(recipe(case, n)?.as_bytes())?;
    Ok(())
}

fn recipe(case: &str, n: usize) -> Result<String, &'static str> {
    let mut recipe = Vec::new();
    for (id, ratio) in [("case1", 2.0), ("case2", 1.5)] {
        if !recipe.is_empty() {
            recipe.push(json!({"command":"file.new","params":{}}));
        }
        quadrant(&mut recipe, case, n, ratio, id)?;
    }
    Ok(format!("[\n {}\n]\n", recipe.iter().map(Value::to_string).collect::<Vec<_>>().join(",\n ")))
}

#[test]
fn reproduces_oracle_recipes() -> Result<(), Box<dyn std::error::Error>> {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../tests/oracle");
    for case in ["coax", "cylinder", "sphere"] {
        let expected = std::fs::read_to_string(root.join(format!("mag-energy-{case}/recipe.json")))?;
        assert!(recipe(case, 16)? == expected, "{case} recipe differs");
    }
    Ok(())
}

fn quadrant(recipe: &mut Vec<Value>, case: &str, n: usize, ratio: f64, id: &str) -> Result<(), &'static str> {
    let coax = case == "coax";
    let cylinder = case == "cylinder";
    let mut add = |command: &str, params: Value| recipe.push(json!({"command":command,"params":params}));
    add("model.units", json!({"system":"m-kg-s-N-Pa"}));

    // Half-layer and half-sector indices include midside nodes. All rays share the origin.
    let mut grid = BTreeMap::new();
    let mut bottom = Vec::new();
    let mut outer = Vec::new();
    let mut point = |i: usize, j: usize| -> Result<usize, &'static str> {
        let &[cos, sin] = DIRECTIONS.get(j * (16 / n)).ok_or("invalid sector")?;
        let next = grid.len() + 1;
        Ok(*grid.entry((i, if i == 0 { 0 } else { j })).or_insert_with(|| {
            let rho = if i <= 2 * n { R * i as f64 / (2 * n) as f64 } else { R * (1.0 + (ratio - 1.0) * (i - 2 * n) as f64 / (2 * n) as f64) };
            let (x, y) = (rho * cos, rho * sin);
            add("mesh.node.add", json!({"label":next,"xyz":[x,y,0]}));
            if j == 0 {
                bottom.push(next);
            }
            if i == 4 * n {
                outer.push((next, x, y));
            }
            next
        }))
    };
    let probe = point(if coax { n } else { 0 }, 0)?;
    let mut elements = Vec::new();
    for i in (0..4 * n).step_by(2) {
        for j in (0..2 * n).step_by(2) {
            let nodes = if i == 0 {
                vec![point(0, 0)?, point(2, j)?, point(2, j + 2)?, point(1, j)?, point(2, j + 1)?, point(1, j + 2)?]
            } else {
                vec![
                    point(i, j)?,
                    point(i + 2, j)?,
                    point(i + 2, j + 2)?,
                    point(i, j + 2)?,
                    point(i + 1, j)?,
                    point(i + 2, j + 1)?,
                    point(i + 1, j + 2)?,
                    point(i, j + 1)?,
                ]
            };
            elements.push(json!({"label":elements.len()+1,"kind":if i==0 {"tri6"} else {"quad8"},"nodes":nodes}));
        }
    }
    for element in elements {
        add("mesh.element.add", element);
    }

    let mut bcs = Vec::new();
    let mut prescribe = |name: String, nodes: Vec<usize>, value: f64| {
        add("model.set.create", json!({"name":name,"nodes":nodes}));
        add("model.boundary_condition.create", json!({"name":name,"target":{"set":name},"type":"magnetic_potential","value":value}));
        bcs.push(name);
    };
    if coax {
        prescribe("Return".into(), outer.iter().map(|p| p.0).collect(), 0.0);
    } else {
        if cylinder {
            prescribe("Mirror".into(), bottom, 0.0);
        }
        for (label, x, y) in outer {
            let value = if cylinder { B * y / (2.0 * ratio.powi(2)) } else { B * x / (3.0 * ratio.powi(3)) };
            // The mirror or the regular axis already fixes the zero endpoint.
            if value != 0.0 {
                prescribe(format!("Outer{label}"), vec![label], value);
            }
        }
    }
    let inner = if coax { "Conductor" } else { "Magnet" };
    let magnet = if coax {
        [0.0; 2]
    } else if cylinder {
        [B / MU, 0.0]
    } else {
        [0.0, B / MU]
    };
    let kind = if case == "sphere" { "axisymmetric" } else { "plane_strain" };
    for (name, labels, mag) in [(inner, 1..=n * n, magnet), ("Air", n * n + 1..=2 * n * n, [0.0; 2])] {
        add("model.set.create", json!({"name":name,"elements":labels.collect::<Vec<_>>()}));
        add("model.material.create", json!({"name":name,"electromagnetic":{"permeability":1.0,"magnetization":mag}}));
        add("model.section.create", json!({"name":name,"set":name,"material":name,"kind":{"type":kind}}));
    }
    let mut loads = Vec::new();
    if coax {
        add("model.load.create", json!({"type":"current_density","name":inner,"set":inner,"density":100.0/(PI*R*R)}));
        loads.push(inner);
    }
    add("model.step.create", json!({"name":"Field","procedure":{"type":"magnetostatic"},"loads":loads,"boundary_conditions":bcs}));
    add("solve.magnetostatic", json!({"step":"Field"}));
    recipe.push(json!({"command":"solve.probe","id":id,"params":{"step":"Field","nodes":[probe],"energy_sets":[inner,"Air"]}}));
    Ok(())
}
