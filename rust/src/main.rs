mod cli;
mod collapse;
mod io;
mod parse;
mod types;

fn main() {
    if let Err(err) = cli::run() {
        eprintln!("Error: {}", err);
        std::process::exit(1);
    }
}
