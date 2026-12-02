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
    let mut y = lines("names.txt");
    y.sort_by_key(|s| coloc_fast::rtext::sort_key(s));
    assert!(y == want, "the order by sort keys is not R's");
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
#[test]
fn fread_parsing() {
    use coloc_fast::fread::parse_fread;
    // values on which fread is known to be one bit off the nearest double, and ordinary ones
    for (s, bits) in [("0.1", 0.1f64.to_bits()), ("123456", 123456f64.to_bits()), ("1e-5", 1e-5f64.to_bits()), ("0.0154905", 0.0154905f64.to_bits()), ("-0.478202", (-0.478202f64).to_bits())] {
        assert_eq!(parse_fread(s).to_bits(), bits, "{s}");
    }
    assert!(parse_fread("NA").is_nan() && parse_fread("").is_nan());
}
#[test]
fn fread_quick_route_agrees_with_the_long_double_route() {
    use coloc_fast::fread::{quick, scale_pow10};
    let mut s = 0x9e3779b97f4a7c15u64;
    let mut next = move || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; s };
    let (mut tried, mut used) = (0u64, 0u64);
    for _ in 0..6_000_000 {
        let digits = 1 + next() % 17;
        let acc = next() % 10u64.pow(digits as u32);
        let k = (next() % 45) as i32 - 22;
        tried += 1;
        if let Some(q) = quick(acc, k) { used += 1; assert_eq!(q.to_bits(), scale_pow10(acc, k).to_bits(), "{acc} scaled by 10^{}", -k); }
    }
    assert!(used * 10 > tried * 8, "the quick route was taken for {used} of {tried}");
}
