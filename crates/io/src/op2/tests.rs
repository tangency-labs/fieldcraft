use super::*;
use fieldcraft_model::ElementKind;

/// Writes the block layout of an OP2 file: our own synthetic files, in either word size and byte
/// order.
struct Writer {
    out: Vec<u8>,
    little: bool,
    word: usize,
}

#[derive(Clone, Copy)]
enum W {
    I(i64),
    R(f64),
}

impl Writer {
    fn new(little: bool, word: usize) -> Self {
        Writer { out: Vec::new(), little, word }
    }
    fn count(&mut self, n: usize) {
        let n = n as u32;
        self.out.extend(if self.little { n.to_le_bytes() } else { n.to_be_bytes() });
    }
    fn block(&mut self, data: &[u8]) {
        self.count(data.len());
        self.out.extend(data);
        self.count(data.len());
    }
    fn words(&self, values: &[W]) -> Vec<u8> {
        let one = |v: &W| {
            let mut b: Vec<u8> = match (*v, self.word) {
                (W::I(i), 4) => (i as i32).to_le_bytes().to_vec(),
                (W::I(i), _) => i.to_le_bytes().to_vec(),
                (W::R(r), 4) => (r as f32).to_le_bytes().to_vec(),
                (W::R(r), _) => r.to_le_bytes().to_vec(),
            };
            if !self.little {
                b.reverse();
            }
            b
        };
        values.iter().flat_map(one).collect()
    }
    fn keys(&mut self, keys: &[i64]) {
        for k in keys {
            let data = self.words(&[W::I(*k)]);
            self.block(&data);
        }
    }
    fn text(&self, text: &str) -> Vec<u8> {
        text.as_bytes().chunks(4).flat_map(|c| (0..self.word).map(|i| c.get(i).copied().unwrap_or(b' '))).collect()
    }
    fn label(&mut self) {
        self.keys(&[3]);
        let date = self.words(&[W::I(1), W::I(2), W::I(26)]);
        self.block(&date);
        self.keys(&[7]);
        let code = self.text("NASTRAN FORT TAPE ID CODE - ");
        self.block(&code);
        self.keys(&[2]);
        let made = self.text("OURTEST ");
        self.block(&made);
        self.keys(&[-1, 0]);
    }
    fn table(&mut self, name: &str) {
        self.keys(&[2]);
        let name = self.text(&format!("{name:<8}"));
        self.block(&name);
        self.keys(&[-1, 7]);
        let trailer = self.words(&[W::I(101); 7]);
        self.block(&trailer);
        self.keys(&[-2, 1, 0, 2]);
        self.block(&name);
        self.keys(&[-3]);
    }
    /// One record, split into two blocks after `split` words.
    fn record(&mut self, n: i64, words: &[W], split: usize) {
        self.keys(&[1, 0]);
        for part in [&words[..split], &words[split..]] {
            if !part.is_empty() {
                self.keys(&[part.len() as i64]);
                let data = self.words(part);
                self.block(&data);
            }
        }
        self.keys(&[-n]);
    }
    fn end_table(&mut self) {
        self.keys(&[1, 0, 0]);
    }
}

fn head(approach: i64, table: i64, subcase: i64, at: W) -> Vec<W> {
    let mut w = vec![W::I(0); IDENT_WORDS];
    w[0] = W::I(approach * 10 + 2);
    w[1] = W::I(table);
    w[3] = W::I(subcase);
    w[4] = at;
    w[8] = W::I(1);
    w[9] = W::I(8);
    w
}

fn rows(points: &[(i64, [f64; 3])]) -> Vec<W> {
    points.iter().flat_map(|(id, u)| [W::I(id * 10 + 2), W::I(1), W::R(u[0]), W::R(u[1]), W::R(u[2]), W::R(0.5), W::R(0.5), W::R(0.5)]).collect()
}

/// One displacement record pair: approach, subcase, time, points.
type Pair<'a> = (i64, i64, f64, &'a [(i64, [f64; 3])]);

fn displacements(w: &mut Writer, name: &str, pairs: &[Pair<'_>]) {
    w.table(name);
    let mut n = 4;
    for (approach, subcase, at, points) in pairs {
        let at = if *approach == 1 { W::I(1) } else { W::R(*at) };
        w.record(n, &head(*approach, 1, *subcase, at), IDENT_WORDS);
        w.record(n + 1, &rows(points), 3);
        n += 2;
    }
    w.end_table();
}

const FIRST: &[(i64, [f64; 3])] = &[(10, [0.0; 3]), (40, [0.0, 0.0, 1.0])];
/// Node 10 moves by (3, 4, 0); the records are in reverse order.
const SECOND: &[(i64, [f64; 3])] = &[(40, [0.0, 0.0, 2.0]), (10, [3.0, 4.0, 0.0])];

/// Two frames of subcase 1, and subcase 2 with the same labels and times.
fn sample(little: bool, word: usize) -> Vec<u8> {
    let mut w = Writer::new(little, word);
    w.label();
    // A matrix whose second column is empty: stepped over.
    w.table("KAA");
    w.keys(&[1, 1, 2]);
    let string = w.words(&[W::I(1), W::R(1.0), W::R(2.0)]);
    w.block(&string);
    w.keys(&[-4, 1, 1, -5]);
    w.end_table();
    displacements(
        &mut w,
        "OUGV1",
        &[(6, 1, 0.0, FIRST), (6, 1, 0.5, SECOND), (6, 2, 0.0, FIRST), (6, 2, 0.5, &[(40, [0.0; 3]), (10, [-1.0, 0.0, 0.0])])],
    );
    w.keys(&[0]);
    w.out
}

fn bar() -> Model {
    let mut m = Model::default();
    m.set_node(10, [0.0; 3]).unwrap();
    m.set_node(40, [1.0, 0.0, 0.0]).unwrap();
    m.set_element(7, ElementKind::Rod2, vec![40, 10]).unwrap();
    m
}

fn mm() -> Unit {
    Unit::parse("mm").unwrap()
}

fn vector(s: &Series, frame: usize, point: usize) -> [f64; 3] {
    std::array::from_fn(|k| s.frames[frame].point_data[DISPLACEMENT].values[3 * point + k])
}

#[test]
fn both_word_sizes_and_byte_orders_give_the_same_displacements() {
    for (little, word) in [(true, 4), (false, 4), (true, 8), (false, 8)] {
        let file = read(&sample(little, word)).unwrap();
        assert_eq!((file.little_endian, file.word), (little, word));
        assert_eq!(file.other_tables, BTreeSet::from(["KAA".to_string()]));
        assert!(file.skipped.is_empty());
        assert_eq!(file.blocks.len(), 4);
        let choice = file.choose(None, Some(1)).unwrap();
        assert_eq!(choice, Choice { table: "OUGV1".into(), subcase: 1, approach: Approach::Transient });
        assert!(!choice.is_basic());
        let (s, unmatched) = series(&file, &choice, &bar(), Basis::Basic, &mm()).unwrap();
        assert!(unmatched.is_empty());
        assert_eq!(s.frames.iter().map(|f| f.time).collect::<Vec<_>>(), [0.0, 0.5]);
        // Node 10 is point 0 whatever the order of the records.
        assert_eq!(vector(&s, 1, 0), [3.0, 4.0, 0.0]);
        assert_eq!(vector(&s, 1, 0).iter().map(|v| v * v).sum::<f64>().sqrt(), 5.0);
        assert_eq!(vector(&s, 1, 1), [0.0, 0.0, 2.0]);
        assert_eq!(s.frames[1].point_data[NODE_LABEL].values, [10.0, 40.0]);
        assert_eq!(s.frames[1].grid.cells, [Cell { vtk_type: 3, points: vec![1, 0] }]);
        assert_eq!(s.frames[1].displacement_unit, Some(mm()));
        // The second subcase has the same labels and times.
        let (s, _) = series(&file, &file.choose(None, Some(2)).unwrap(), &bar(), Basis::Basic, &mm()).unwrap();
        assert_eq!(vector(&s, 1, 0), [-1.0, 0.0, 0.0]);
    }
}

/// A frame turned by +90° about Z: the magnitude alone would not tell a wrong basis.
#[test]
fn components_along_local_axes_are_turned_into_the_basic_system() {
    let file = read(&sample(true, 4)).unwrap();
    let axes = Basis::Axes([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
    let (s, _) = series(&file, &file.choose(None, Some(1)).unwrap(), &bar(), axes, &mm()).unwrap();
    assert_eq!(vector(&s, 1, 0), [-4.0, 3.0, 0.0]);
    assert_eq!(vector(&s, 1, 1), [0.0, 0.0, 2.0]);
}

/// The same vectors through a VTU file.
#[test]
fn the_vectors_equal_those_of_a_vtu_of_the_same_mesh() {
    use crate::vtk::{Encoding, Field as Out, Location, write_vtu};
    let model = bar();
    let file = read(&sample(true, 4)).unwrap();
    let (s, _) = series(&file, &file.choose(None, Some(1)).unwrap(), &model, Basis::Basic, &Unit::parse("m").unwrap()).unwrap();
    let field =
        Out { name: DISPLACEMENT.into(), location: Location::Point, components: 3, values: vec![3.0, 4.0, 0.0, 0.0, 0.0, 2.0], integer: false };
    let text = write_vtu(&model, &[field], &[], Encoding::Ascii).unwrap();
    let vtu = crate::vtu::read_with_unit(text.as_bytes(), 0.5, MAX_BYTES, None).unwrap();
    assert_eq!(vtu.point_data[DISPLACEMENT], s.frames[1].point_data[DISPLACEMENT]);
    assert_eq!(vtu.point_data[NODE_LABEL].values, s.frames[1].point_data[NODE_LABEL].values);
    assert_eq!(vtu.grid, s.frames[1].grid);
}

#[test]
fn a_choice_is_asked_for_when_the_file_leaves_one() {
    let file = read(&sample(true, 4)).unwrap();
    assert!(matches!(file.choose(None, None), Err(Ambiguous::Subcase(m)) if m.contains("1, 2")));
    assert!(matches!(file.choose(None, Some(9)), Err(Ambiguous::None(m)) if m.contains("OUGV1 subcase 2")));
    assert!(matches!(file.choose(Some("BOUGV1"), None), Err(Ambiguous::None(_))));
    let mut w = Writer::new(true, 4);
    displacements(&mut w, "OUGV1", &[(1, 1, 0.0, FIRST)]);
    displacements(&mut w, "BOUGV1", &[(1, 1, 0.0, SECOND)]);
    w.keys(&[0]);
    let file = read(&w.out).unwrap();
    assert!(matches!(file.choose(None, None), Err(Ambiguous::Table(m)) if m.contains("BOUGV1, OUGV1")));
    let choice = file.choose(Some("BOUGV1"), None).unwrap();
    assert!(choice.is_basic());
    let (s, _) = series(&file, &choice, &bar(), Basis::Basic, &mm()).unwrap();
    assert_eq!((s.frames.len(), s.frames[0].time, vector(&s, 0, 0)), (1, 0.0, [3.0, 4.0, 0.0]));
}

#[test]
fn records_that_are_not_read_are_reported_with_the_reason() {
    let mut w = Writer::new(true, 4);
    w.table("OUGV1");
    let mut complex = head(5, 1001, 3, W::R(20.0));
    complex[8] = W::I(2);
    complex[9] = W::I(14);
    let mut thermal = head(1, 1, 4, W::I(1));
    thermal[22] = W::I(1);
    let mut n = 4;
    for h in [complex, thermal, head(2, 7, 5, W::I(1)), head(2, 7, 5, W::I(2)), head(5, 1, 6, W::R(3.0))] {
        w.record(n, &h, IDENT_WORDS);
        w.record(n + 1, &rows(FIRST), 16);
        n += 2;
    }
    w.record(n, &head(1, 1, 7, W::I(1)), IDENT_WORDS);
    let mut mixed = rows(FIRST);
    mixed.extend([W::I(992), W::I(2), W::R(1.0), W::R(0.0), W::R(0.0), W::R(0.0), W::R(0.0), W::R(0.0)]);
    w.record(n + 1, &mixed, 24);
    w.end_table();
    w.keys(&[0]);
    let file = read(&w.out).unwrap();
    let found: Vec<(i64, &str, usize)> = file.skipped.iter().map(|(s, n)| (s.subcase, s.reason.as_str(), *n)).collect();
    assert_eq!(
        found,
        [
            (3, "complex, random or SORT2 displacements", 1),
            (4, "temperatures or scaled response spectra", 1),
            (5, "eigenvectors", 2),
            (6, "displacements of approach code 5", 1),
            (7, "scalar, extra or modal points", 1),
        ]
    );
    assert_eq!(file.blocks.len(), 1);
    assert_eq!(file.blocks[0].points.len(), 2);
}

/// Refusals of a file that does not cover the mesh, and the grid points the mesh lacks.
#[test]
fn a_frame_must_give_every_node_one_displacement() {
    let one = |pairs: &[Pair<'_>]| {
        let mut w = Writer::new(true, 4);
        displacements(&mut w, "OUGV1", pairs);
        w.keys(&[0]);
        let file = read(&w.out).unwrap();
        series(&file, &file.choose(None, None).unwrap(), &bar(), Basis::Basic, &mm())
    };
    let refused = |r: Result<(Series, Vec<u32>)>, part: &str| {
        let e = r.unwrap_err().to_string();
        assert!(e.contains(part), "{e}");
    };
    refused(one(&[(6, 1, 0.0, FIRST), (6, 1, 1.0, &FIRST[..1])]), "no displacement for 1 of the mesh's 2 nodes: 40");
    refused(one(&[(1, 1, 0.0, &[FIRST[0], FIRST[1], FIRST[0]])]), "grid point 10 has two displacements");
    refused(one(&[(6, 1, 1.0, FIRST), (6, 1, 0.5, FIRST)]), "do not increase");
    refused(one(&[(1, 1, 0.0, FIRST), (1, 1, 0.0, FIRST)]), "several results");
    let (s, unmatched) = one(&[(10, 1, 0.25, &[FIRST[0], (99, [1.0; 3]), FIRST[1]])]).unwrap();
    assert_eq!((unmatched, s.frames[0].time), (vec![99], 0.25));
}

#[test]
fn damaged_files_are_refused() {
    let good = sample(true, 4);
    // Cut anywhere, it never reads as a complete file.
    for end in 0..good.len() {
        assert!(read(&good[..end]).is_err(), "{end}");
    }
    // Every byte count declared far beyond the file.
    let mut at = 0;
    while at < good.len() {
        let len = u32::from_le_bytes(good[at..at + 4].try_into().unwrap()) as usize;
        let mut bad = good.clone();
        bad[at..at + 4].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(read(&bad).is_err(), "{at}");
        at += len + 8;
    }
    // Any single byte changed gives a result or an error, never a panic.
    for at in 0..good.len() {
        let mut bad = good.clone();
        bad[at] ^= 0xff;
        if let Ok(file) = read(&bad)
            && let Ok(choice) = file.choose(None, Some(1))
        {
            let _ = series(&file, &choice, &bar(), Basis::Basic, &mm());
        }
    }
    assert!(read(b"").is_err());
    assert!(read(b"$ a deck").is_err());
    let mut w = Writer::new(true, 4);
    displacements(&mut w, "OUGV1", &[(1, 1, 0.0, &[(10, [f64::NAN, 0.0, 0.0])])]);
    w.keys(&[0]);
    assert!(read(&w.out).unwrap_err().to_string().contains("not finite"));
}
