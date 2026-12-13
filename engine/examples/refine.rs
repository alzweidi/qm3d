//! Same hard-slit calculation as the browser, without the WebAssembly bridge.
use qm3d::aperture::calculate;
fn main() {
    let half = std::env::args().any(|x| x == "--half");
    let grids: Vec<_> = std::env::args()
        .skip(1)
        .filter(|x| x != "--half")
        .map(|x| x.parse::<usize>().expect("use grid sizes, e.g. 64 128 256"))
        .collect();
    for n in if grids.is_empty() {
        vec![64, 128, 256]
    } else {
        grids
    } {
        let now = std::time::Instant::now();
        let r = calculate(n, 16, 3, usize::from(half), 8.)
            .expect("choose a multiple of 32 in 64..=512");
        println!(
            "{n}³  steps {}  p {:.13}  beyond {:.13}  wall {}  {:.2?}",
            14 * (n / 16).pow(2) * (1 + usize::from(half)),
            r.probability,
            r.beyond,
            r.solid,
            now.elapsed()
        );
    }
}
