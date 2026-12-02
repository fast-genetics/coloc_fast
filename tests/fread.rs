// Numbers as data.table::fread reads them (src/fread.rs).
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
