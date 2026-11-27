fn main() {
    if let Err(err) = kira_cluster::run_cli() {
        eprintln!("ERROR {}", err);
        std::process::exit(err.exit_status());
    }
}
