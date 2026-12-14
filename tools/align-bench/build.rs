use std::{env, path::PathBuf};

fn main() {
    #[cfg(feature = "lwfa")]
    {
        println!("cargo:rerun-if-env-changed=LWFA_INCLUDE_DIR");
        let dir = env::var_os("LWFA_INCLUDE_DIR").map(PathBuf::from)
            .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target/wavefront_local/cpp/src"));
        assert!(dir.join("lbiwfa.hpp").is_file(), "set LWFA_INCLUDE_DIR to wavefront_local/cpp/src (see README.md)");
        println!("cargo:rerun-if-changed={}", dir.display());
        println!("cargo:rerun-if-changed=src/local/lwfa.cpp");
        cc::Build::new().cpp(true).std("c++23")
            // Empty upstream rows compute unused indexes from sentinel
            // diagonals, and failed overlaps return unused coordinates.
            .flag("-fwrapv").flag("-ftrivial-auto-var-init=zero")
            .flag("-isystem").flag(dir.as_os_str())
            .file("src/local/lwfa.cpp").compile("local_wavefront");
    }
    #[cfg(feature = "parasail")]
    {
        println!("cargo:rerun-if-env-changed=PARASAIL_LIB_DIR");
        let dir = env::var_os("PARASAIL_LIB_DIR").map(PathBuf::from)
            .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target/parasail-build"));
        println!("cargo:rerun-if-changed={}", dir.join("libparasail.a").display());
        println!("cargo:rustc-link-search=native={}", dir.display());
    }
    println!("cargo:rerun-if-changed=heap.c");
    let os = env::var("CARGO_CFG_TARGET_OS").unwrap();
    let gnu = env::var("CARGO_CFG_TARGET_ENV").unwrap() == "gnu";
    let linkage = match os.as_str() {
        "macos" => "-dynamiclib",
        "linux" if gnu => "-shared",
        _ => return, // Native Criterion timings do not require the heap sampler.
    };
    let output = PathBuf::from(env::var_os("OUT_DIR").unwrap()).join("bitfront-heap.so");
    let status = cc::Build::new().get_compiler().to_command()
        .args([linkage, "-std=c11", "-fPIC", "-fno-builtin", "-pthread", "heap.c", "-o"])
        .arg(output).status().expect("could not compile the benchmark heap sampler");
    assert!(status.success(), "heap sampler compilation failed: {status}");
}
