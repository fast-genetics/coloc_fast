// The order R gives to names (tests/golden/collate: R's own sort of 6,000 names), and its
// writing of numbers as text.
use coloc_fast::rtext::{collate, format_r};
fn lines(f: &str) -> Vec<String> { std::fs::read_to_string(format!("tests/golden/collate/{f}")).unwrap().lines().map(|s| s.to_string()).collect() }
#[test]
fn names_sort_as_in_r() {
    let mut x = lines("names.txt");
    x.sort_by(|a, b| collate(a, b));
    let want = lines("sorted.txt");
    let bad = x.iter().zip(&want).position(|(a, b)| a != b);
    assert!(bad.is_none(), "first difference at {:?}: {:?} against R's {:?}", bad, bad.map(|i| &x[i]), bad.map(|i| &want[i]));
}
#[test]
fn keys_of_two_columns_sort_as_in_r() {
    let keys: Vec<String> = lines("pairs.txt").iter().map(|l| { let (a, b) = l.split_once('\t').unwrap(); format!("{a}\r{}", format_r(b.parse().unwrap(), 15)) }).collect();
    let mut o: Vec<usize> = (0..keys.len()).collect();
    o.sort_by(|&a, &b| collate(&keys[a], &keys[b]));
    let want: Vec<usize> = lines("pairs_order.txt").iter().map(|s| s.parse::<usize>().unwrap() - 1).collect();
    let bad = o.iter().zip(&want).position(|(a, b)| a != b);
    assert!(bad.is_none(), "first difference at {:?}: {:?} against R's {:?}", bad, bad.map(|i| &keys[o[i]]), bad.map(|i| &keys[want[i]]));
}
#[test]
fn numbers_as_text() {
    let want = lines("as_character.txt")[0].split('\t').map(|s| s.to_string()).collect::<Vec<_>>();
    let x = [1e5, 123456.0, 99999.0, 1e6, 2e5, 1e15, 1e-5, 100000.0, 0.1 + 0.2, 1.0 / 3.0, 1e5 + 0.5, 123456789012.0, 1e22, 5e-324];
    let got: Vec<String> = x.iter().map(|&v| format_r(v, 15)).collect();
    assert_eq!(got, want);
}
