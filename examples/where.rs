// Where the time of one dataset goes (a developer's aid): cargo run --release --example where
use coloc_fast::abf::{prepare_numeric, Numeric};
use fast_libm::Glibc;
fn main() {
    let n = 7000usize;
    let mut s = 1u64; let mut u = move || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 };
    let maf: Vec<f64> = (0..n).map(|_| 0.01 + 0.49 * u()).collect();
    let v: Vec<f64> = maf.iter().map(|m| 1.0 / (2.0 * 20000.0 * m * (1.0 - m))).collect();
    let b: Vec<f64> = v.iter().map(|v| (u() - 0.5) * 4.0 * v.sqrt()).collect();
    let t = std::time::Instant::now();
    for _ in 0..200 { std::hint::black_box(prepare_numeric(&Numeric { beta: &b, varbeta: &v, maf: &maf, n: 20000.0, quant: true }, "1")); }
    println!("prepare_numeric, quant, no big z: {:.1} us", t.elapsed().as_secs_f64() * 1e6 / 200.0);
    let t = std::time::Instant::now();
    for _ in 0..200 { std::hint::black_box(prepare_numeric(&Numeric { beta: &b, varbeta: &v, maf: &maf, n: 20000.0, quant: false }, "1")); }
    println!("the same, cc (no lm): {:.1} us", t.elapsed().as_secs_f64() * 1e6 / 200.0);
    let x = fast_rstats::linalg::Matrix::new(n, 1, v.iter().map(|v| 1.0 / v).collect());
    let t = std::time::Instant::now();
    for _ in 0..200 { std::hint::black_box(fast_rstats::stats::lm(&x, &maf, None, false).unwrap()); }
    println!("lm alone: {:.1} us", t.elapsed().as_secs_f64() * 1e6 / 200.0);
    let t = std::time::Instant::now();
    for _ in 0..200 { std::hint::black_box(fast_rstats::stats::lm_fit(&x, &maf).unwrap()); }
    println!("lm_fit alone: {:.1} us", t.elapsed().as_secs_f64() * 1e6 / 200.0);
    let t = std::time::Instant::now();
    for _ in 0..200 { let mut xx = x.data.clone(); let mut qraux = [0.0]; let mut jp = [1usize]; std::hint::black_box(fast_rstats::stats::lm::dqrdc2(&mut xx, n, n, 1, 1e-7, &mut qraux, &mut jp)); }
    println!("dqrdc2 alone: {:.1} us", t.elapsed().as_secs_f64() * 1e6 / 200.0);
    let t = std::time::Instant::now();
    for _ in 0..200 { std::hint::black_box(b.iter().map(|&z| fast_rlib::nmath::pnorm(-z.abs() * 100.0, 0.0, 1.0, true, false)).sum::<f64>()); }
    println!("pnorm x n: {:.1} us", t.elapsed().as_secs_f64() * 1e6 / 200.0);
    let t = std::time::Instant::now();
    for _ in 0..200 { std::hint::black_box(maf.iter().map(|&z| z.glibc_ln() + z.glibc_exp()).sum::<f64>()); }
    println!("ln + exp x n: {:.1} us", t.elapsed().as_secs_f64() * 1e6 / 200.0);
    let t = std::time::Instant::now();
    for _ in 0..200 { std::hint::black_box(coloc_fast::abf::logsum(&b)); }
    println!("logsum: {:.1} us", t.elapsed().as_secs_f64() * 1e6 / 200.0);
}
