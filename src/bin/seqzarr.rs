fn main() {
    std::panic::set_hook(Box::new(|p| {
        let m = p.payload();
        let m =
            m.downcast_ref::<String>().map(|s| s.as_str()).or(m.downcast_ref::<&str>().copied()).unwrap_or("failed");
        eprintln!("error: {m}");
        if std::env::var_os("RUST_BACKTRACE").is_some() {
            eprintln!("at {:?}", p.location())
        }
    }));
    let a: Vec<String> = std::env::args().skip(1).collect();
    let code = std::panic::catch_unwind(|| seqzarr::cli::run(&a)).unwrap_or(101);
    std::process::exit(code)
}
