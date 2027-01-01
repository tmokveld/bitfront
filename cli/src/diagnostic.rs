use crate::args::Cli;
use clap::error::{ContextKind, ContextValue, ErrorKind};
use clap::{Parser, ValueEnum};
use serde_json::{Value, json};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

#[derive(Clone, Copy, ValueEnum)]
pub enum ErrorFormat {
    Text,
    Json,
}

pub fn parse() -> Result<Cli, ExitCode> {
    Cli::try_parse().map_err(|error| {
        if error.use_stderr() && json_requested() {
            report_usage(&error);
        } else {
            // Let clap choose the stream, styling and layout, including for help and version.
            let _ = error.print();
        }
        ExitCode::from(error.exit_code() as u8)
    })
}

// A failed parse gives us no Cli and may stop before reaching the global option.
// Only rescan argv on that path, and never treat a literal after `--` as a flag.
fn json_requested() -> bool {
    let mut after_flag = false;
    for arg in std::env::args_os().skip(1).take_while(|arg| arg != "--") {
        if arg == "--error-format=json" || (after_flag && arg == "json") {
            return true;
        }
        after_flag = arg == "--error-format";
    }
    false
}

fn report_usage(error: &clap::Error) {
    let code = match error.kind() {
        ErrorKind::InvalidValue | ErrorKind::ValueValidation => "invalid_value",
        ErrorKind::UnknownArgument => "unknown_argument",
        ErrorKind::InvalidSubcommand => "invalid_subcommand",
        ErrorKind::ArgumentConflict => "argument_conflict",
        ErrorKind::MissingRequiredArgument => "missing_required_argument",
        ErrorKind::MissingSubcommand | ErrorKind::DisplayHelpOnMissingArgumentOrSubcommand => {
            "missing_subcommand"
        }
        ErrorKind::InvalidUtf8 => "invalid_utf8",
        ErrorKind::TooManyValues | ErrorKind::TooFewValues | ErrorKind::WrongNumberOfValues => {
            "wrong_value_count"
        }
        _ => "invalid_arguments",
    };
    let mut diagnostic = json!({"kind": "usage", "code": code});
    for (context, value) in error.context() {
        let field = match context {
            ContextKind::InvalidArg => "argument",
            ContextKind::InvalidSubcommand => "subcommand",
            ContextKind::InvalidValue => "value",
            ContextKind::PriorArg => "conflicts_with",
            ContextKind::SuggestedArg | ContextKind::SuggestedValue | ContextKind::SuggestedSubcommand => {
                "suggestion"
            }
            _ => continue,
        };
        diagnostic[field] = value.to_string().into();
    }
    if let Some(ContextValue::Strings(values)) = error.get(ContextKind::ValidValue)
        && !values.is_empty()
    {
        diagnostic["valid_values"] = json!(values);
    }
    let mut message = error.to_string();
    message.truncate(message.trim_end().len());
    emit(diagnostic, message);
}

// Keep the zero-based input index separate from the formatted message.
// Query indices continue across files, even if a later file cannot be opened.
#[derive(Debug)]
struct RecordError {
    file: PathBuf,
    kind: &'static str,
    index: u64,
    source: io::Error,
}

impl std::fmt::Display for RecordError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {} {}: {}", self.file.display(), self.kind, self.index, self.source)
    }
}

impl std::error::Error for RecordError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.source)
    }
}

pub fn record(file: &Path, kind: &'static str, index: u64, source: io::Error) -> io::Error {
    io::Error::new(source.kind(), RecordError { file: file.into(), kind, index, source })
}

pub fn report(format: ErrorFormat, error: &io::Error) {
    match format {
        ErrorFormat::Text => {
            let _ = crate::render::diagnostic(error);
        }
        ErrorFormat::Json => {
            let code = match error.kind() {
                io::ErrorKind::InvalidInput => "invalid_input",
                io::ErrorKind::InvalidData => "invalid_data",
                io::ErrorKind::UnexpectedEof => "unexpected_eof",
                io::ErrorKind::NotFound => "not_found",
                io::ErrorKind::AlreadyExists => "already_exists",
                io::ErrorKind::PermissionDenied => "permission_denied",
                io::ErrorKind::IsADirectory => "is_a_directory",
                io::ErrorKind::NotADirectory => "not_a_directory",
                io::ErrorKind::StorageFull => "storage_full",
                _ => "other",
            };
            let mut diagnostic = json!({"kind": "runtime", "code": code});
            if let Some(record) = error.get_ref().and_then(|e| e.downcast_ref::<RecordError>()) {
                diagnostic["file"] = record.file.to_string_lossy().as_ref().into();
                diagnostic[format!("{}_index", record.kind)] = record.index.into();
                if let Some(bitfront::graph::StrandError::InvalidDna { index, byte }) = record
                    .source
                    .get_ref()
                    .and_then(|e| e.downcast_ref::<bitfront::graph::StrandError>())
                {
                    diagnostic["query_offset"] = (*index).into();
                    diagnostic["byte"] = (*byte).into();
                }
            }
            if let Some(input) = error
                .get_ref()
                .and_then(|e| e.downcast_ref::<crate::graph::ReadError>())
            {
                use bitfront::graph::io::Error;
                diagnostic["file"] = input.path.to_string_lossy().as_ref().into();
                if let Error::Gfa { line, field, .. } = &input.error {
                    diagnostic["line"] = (*line).into();
                    diagnostic["field"] = (*field).into();
                } else if let Some((section, record)) = input.error.snapshot_record() {
                    diagnostic["section"] = section.into();
                    diagnostic["record"] = record.into();
                }
            }
            emit(diagnostic, error.to_string());
        }
    }
}

fn emit(mut diagnostic: Value, message: String) {
    diagnostic["message"] = message.into();
    // The original failure may itself be a write error on stderr.
    let _ = writeln!(io::stderr().lock(), "{diagnostic}");
}
