use std::{env, path::PathBuf};

#[cfg(feature = "ksw2")]
fn ksw2() {
    const REV: &str = "3c28777e7e2dcc90f825de1b9f17a89cca7d4452";
    let dir = PathBuf::from("target/minimap2-2.31");
    let git = |args: &[&str]| std::process::Command::new("git").current_dir(&dir).args(args).output()
        .expect("fetch minimap2 first: python3 tools/align-bench/ksw2/run.py build");
    let head = git(&["rev-parse", "HEAD"]);
    assert_eq!(String::from_utf8_lossy(&head.stdout).trim(), REV, "expected minimap2 v2.31");
    assert!(git(&["diff", "--quiet", "HEAD", "--"]).status.success(), "modified minimap2 sources");
    let mut c = cc::Build::new();
    c.include(&dir).define("HAVE_KALLOC", None).file("src/ksw2/native.c").opt_level(3);
    println!("cargo:rerun-if-changed=src/ksw2/native.c");
    for file in [".git/HEAD", "ksw2.h", "kalloc.h", "sse2neon/emmintrin.h", "kalloc.c",
                 "ksw2_extz2_sse.c", "ksw2_extd2_sse.c", "ksw2_ll_sse.c"] {
        println!("cargo:rerun-if-changed={}", dir.join(file).display());
        if file.ends_with(".c") { c.file(dir.join(file)); }
    }
    match env::var("CARGO_CFG_TARGET_ARCH").unwrap().as_str() {
        "aarch64" => c.include(dir.join("sse2neon")).define("__SSE2__", None)
            .define("KSW_SSE2_ONLY", None).flag("-fsigned-char").flag("-mcpu=native"),
        "x86_64" => c.flag("-march=native").flag("-msse4.1"),
        _ => panic!("the KSW2 panel requires native AArch64 or x86-64 with SSE4.1"),
    };
    c.compile("minimap_ksw2");
}

fn main() {
    #[cfg(feature = "ksw2")]
    ksw2();
    #[cfg(any(feature = "seqan3", feature = "ssw"))]
    {
        let mut cpp = cc::Build::new();
        cpp.cpp(true).std("c++23").file("src/local/sw.cpp");
        println!("cargo:rerun-if-changed=src/local/sw.cpp");
        #[cfg(feature = "seqan3")]
        {
            println!("cargo:rerun-if-env-changed=SEQAN3_INCLUDE_DIR");
            let dir = env::var_os("SEQAN3_INCLUDE_DIR").map(PathBuf::from)
                .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target/seqan3/include"));
            assert!(dir.join("seqan3/version.hpp").is_file(), "set SEQAN3_INCLUDE_DIR to seqan3/include (see README.md)");
            println!("cargo:rerun-if-changed={}", dir.join("seqan3").display());
            cpp.define("BF_SEQAN3", None).flag("-isystem").flag(dir.as_os_str());
        }
        #[cfg(feature = "ssw")]
        let ssw = {
            println!("cargo:rerun-if-env-changed=SSW_SRC_DIR");
            let dir = env::var_os("SSW_SRC_DIR").map(PathBuf::from)
                .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target/ssw/src"));
            assert!(dir.join("ssw.c").is_file(), "set SSW_SRC_DIR to ssw/src (see README.md)");
            for file in ["ssw.c", "ssw.h", "sse2neon.h"] {
                println!("cargo:rerun-if-changed={}", dir.join(file).display());
            }
            cpp.define("BF_SSW", None).include(&dir);
            dir.join("ssw.c")
        };
        cpp.compile("local_sw");
        #[cfg(feature = "ssw")]
        cc::Build::new().file(ssw).compile("ssw");
    }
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
