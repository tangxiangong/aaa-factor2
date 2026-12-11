fn main() -> std::io::Result<()> {
    let mode = std::env::args().nth(1).unwrap_or_default();
    match mode.as_str() {
        "figures" => aaa_factor2::figures::sweep_plots(),
        "fit" => aaa_factor2::experiments::custom(&std::env::args().skip(2).collect::<Vec<_>>()),
        "reproduce" | "sweep" | "precision-baseline" => aaa_factor2::experiments::run(&mode),
        _ => Err(std::io::Error::other(
            "usage: aaa-factor2 reproduce|sweep|precision-baseline|figures|fit",
        )),
    }
}
