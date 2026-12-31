//! Stage exports on their destination filesystems. No final name ever
//! points to a partially encoded file. A hard link creates it without
//! replacing a competing writer, including a dangling symlink.

use super::Export;
use crate::args::at;
use std::{
    fs::{self, File},
    io::{self, BufWriter, ErrorKind, Write},
    path::{Path, PathBuf},
};

struct Pending {
    export: Export,
    dest: PathBuf,
    staged: PathBuf,
    file: Option<File>,
}

#[derive(Default)]
pub(super) struct Outputs {
    files: Vec<Pending>,
    folders: Vec<PathBuf>,
}

fn vacant(path: &Path) -> io::Result<()> {
    match path.symlink_metadata() {
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(()),
        Err(e) => Err(e),
        Ok(_) => Err(io::Error::new(
            ErrorKind::AlreadyExists,
            "refusing to overwrite an existing path",
        )),
    }
}

fn new_folder(parent: &Path) -> io::Result<PathBuf> {
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    for i in 0..128 {
        let folder = parent.join(format!(".bitfront-{}-{i}.partial", std::process::id()));
        match builder.create(&folder) {
            Ok(()) => return Ok(folder),
            Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
    Err(io::Error::new(
        ErrorKind::AlreadyExists,
        "cannot create staging directory",
    ))
}

impl Outputs {
    pub(super) fn add(&mut self, path: &Path, export: Export) -> io::Result<()> {
        self.reserve(path, export).map_err(|e| at(path, e))
    }

    fn reserve(&mut self, path: &Path, export: Export) -> io::Result<()> {
        let name = path
            .file_name()
            .filter(|name| {
                path != Path::new("-")
                    && path
                        .as_os_str()
                        .as_encoded_bytes()
                        .ends_with(name.as_encoded_bytes())
            })
            .ok_or_else(|| {
                io::Error::new(
                    ErrorKind::InvalidInput,
                    "expected a new output file, not stdout or a directory",
                )
            })?;
        vacant(path)?;
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."))
            .canonicalize()?;
        // Use the destination basename in a private sibling directory. The
        // filesystem checks aliases under its own case and normalization rules.
        let folder = match self.folders.iter().find(|p| p.parent() == Some(&parent)) {
            Some(folder) => folder,
            None => {
                self.folders.push(new_folder(&parent)?);
                self.folders.last().unwrap()
            }
        };
        let staged = folder.join(name);
        let file = File::create_new(&staged).map_err(|e| {
            if e.kind() == ErrorKind::AlreadyExists {
                io::Error::new(
                    ErrorKind::InvalidInput,
                    "use distinct paths for all side outputs",
                )
            } else {
                e
            }
        })?;
        self.files.push(Pending {
            export,
            dest: parent.join(name),
            staged,
            file: Some(file),
        });
        Ok(())
    }

    pub(super) fn write(
        &mut self,
        mut encode: impl FnMut(Export, &mut BufWriter<File>) -> io::Result<()>,
    ) -> io::Result<()> {
        for file in &mut self.files {
            let mut out = BufWriter::new(file.file.take().unwrap());
            encode(file.export, &mut out)
                .and_then(|()| out.flush())
                .and_then(|()| out.get_ref().sync_all())
                .map_err(|e| at(&file.dest, e))?;
        }
        Ok(())
    }

    pub(super) fn publish(self) -> io::Result<()> {
        // Recheck the full set before publishing the first name. Each link is
        // atomic. A concurrent creator can still win between individual links.
        for file in &self.files {
            vacant(&file.dest).map_err(|e| at(&file.dest, e))?;
        }
        for file in &self.files {
            fs::hard_link(&file.staged, &file.dest).map_err(|e| at(&file.dest, e))?;
        }
        Ok(())
    }
}

impl Drop for Outputs {
    fn drop(&mut self) {
        for file in &mut self.files {
            drop(file.file.take());
            let _ = fs::remove_file(&file.staged);
        }
        for folder in &self.folders {
            let _ = fs::remove_dir(folder);
        }
    }
}

#[test]
fn late_destination_collision_preserves_the_competing_file() {
    let parent = std::env::temp_dir().join(format!("bitfront-race-{}", std::process::id()));
    fs::create_dir(&parent).unwrap();
    let a = parent.join("a");
    let b = parent.join("b");
    let mut outputs = Outputs::default();
    outputs.add(&a, Export::Paths).unwrap();
    outputs.add(&b, Export::Paths).unwrap();
    outputs
        .write(|_, file| file.write_all(b"complete"))
        .unwrap();
    assert!(!a.exists() && !b.exists());
    fs::write(&b, b"competing").unwrap();
    assert_eq!(
        outputs.publish().unwrap_err().kind(),
        ErrorKind::AlreadyExists
    );
    assert_eq!(fs::read(&b).unwrap(), b"competing");
    fs::remove_file(b).unwrap();
    fs::remove_dir(parent).unwrap();
}
