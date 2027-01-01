use crate::args::Cli;
use clap::{Arg, ArgAction, Command, CommandFactory};
use serde_json::{Map, Value, json};
use std::any::TypeId;
use std::io::{self, Write};
use std::num::NonZeroUsize;
use std::path::PathBuf;

// Use argv spellings, not derive field names, including in constraint references.
fn name(arg: &Arg) -> String {
    if let Some(long) = arg.get_long() {
        format!("--{long}")
    } else if let Some(short) = arg.get_short() {
        format!("-{short}")
    } else {
        arg.get_id().to_string()
    }
}

fn argument(arg: &Arg) -> Value {
    let range = arg.get_num_args().expect("built command");
    let required = arg.is_required_set();
    let min = if arg.is_positional() && !required {
        0
    } else {
        range.min_values()
    };
    let max = (range.max_values() != usize::MAX).then_some(range.max_values());
    let mut spec = json!({"arity": [min, max], "required": required});
    if let Some(help) = arg.get_long_help().or(arg.get_help()) {
        spec["help"] = help.to_string().into();
    }
    if max.is_none() {
        spec["variadic"] = true.into();
    }
    if arg.is_global_set() {
        spec["global"] = true.into();
    }
    if arg.is_positional() {
        spec["name"] = name(arg).into();
    } else {
        if matches!(arg.get_action(), ArgAction::Append | ArgAction::Count) {
            spec["repeatable"] = true.into();
        }
        let aliases: Vec<_> = arg
            .get_short()
            .filter(|_| arg.get_long().is_some())
            .into_iter()
            .chain(arg.get_visible_short_aliases().into_iter().flatten())
            .map(|short| format!("-{short}"))
            .chain(
                arg.get_visible_aliases()
                    .into_iter()
                    .flatten()
                    .map(|long| format!("--{long}")),
            )
            .collect();
        if !aliases.is_empty() {
            spec["aliases"] = aliases.into();
        }
    }
    if let [default] = arg.get_default_values() {
        spec["default"] = if range.takes_values() {
            default.to_string_lossy().into_owned().into()
        } else {
            (default.as_os_str() == "true").into()
        };
    }
    if !range.takes_values() {
        spec["kind"] = "flag".into();
        return spec;
    }
    if let Some(names) = arg.get_value_names() {
        spec["value_names"] = names.iter().map(|n| Value::from(n.as_str())).collect();
    }
    let choices = arg.get_possible_values();
    let ty = arg.get_value_parser().type_id();
    let kind = if !choices.is_empty() {
        spec["choices"] = choices
            .iter()
            .filter(|v| !v.is_hide_set())
            .map(|v| Value::from(v.get_name()))
            .collect();
        "enum"
    } else if ty == TypeId::of::<PathBuf>() {
        "path"
    } else if ty == TypeId::of::<usize>() || ty == TypeId::of::<NonZeroUsize>() {
        spec["minimum"] = usize::from(ty == TypeId::of::<NonZeroUsize>()).into();
        "integer"
    } else if ty == TypeId::of::<i64>() {
        spec["minimum"] = i64::MIN.into();
        spec["maximum"] = i64::MAX.into();
        "integer"
    } else if ty == TypeId::of::<f32>() {
        "number"
    } else if ty == TypeId::of::<[usize; 3]>()
        || ty == TypeId::of::<[usize; 4]>()
        || ty == TypeId::of::<[usize; 5]>()
    {
        "integer_csv"
    } else {
        "string"
    };
    spec["kind"] = kind.into();
    spec
}

fn describe(cmd: &Command, root: bool) -> Value {
    let mut spec =
        json!({"help": cmd.get_long_about().or(cmd.get_about()).map(ToString::to_string)});
    let mut options = Map::new();
    let mut positionals = Vec::new();
    let mut conflicts = Vec::new();
    for arg in cmd
        .get_arguments()
        .filter(|a| !a.is_hide_set() && (root || !a.is_global_set()))
    {
        if arg.is_positional() {
            positionals.push(argument(arg));
        } else {
            options.insert(name(arg), argument(arg));
        }
        for other in cmd.get_arg_conflicts_with(arg) {
            if !other.is_hide_set() {
                conflicts.push(json!([name(arg), name(other)]));
            }
        }
    }
    // These defaults apply only when the weighted method was selected.
    if cmd.get_name() == "consensus" {
        let weights = bitfront::poa::ConsensusWeights::default();
        for (name, default) in [
            ("--edge-weight", weights.edge_weight.to_string()),
            ("--node-weight", weights.node_weight.to_string()),
            ("--min-edge-support", weights.min_edge_support.to_string()),
        ] {
            options[name]["requires_value"] = json!({"--method": "weighted"});
            options[name]["default"] = default.into();
        }
    }
    if let Some(strand) = options.get_mut("--strand") {
        strand["default"] = "forward".into();
        if cmd.get_name() == "support" {
            spec["output_fields"] = json!(crate::graph::support::COLUMNS);
            options["--filter"]["requires_by_choice"] = json!({
                "exclude-strand-ties":{"--strand":"both"},
                "exclude-ties":{"--strand":"both"}
            });
        } else {
            strand["explicit_output_field"] = "strand".into();
            use crate::graph::report::{STRAND_FIELDS, WALK_FIELDS};
            for (flag, fields) in [
                ("--strand-evidence", &STRAND_FIELDS[..]),
                ("--alternative", &WALK_FIELDS[..]),
            ] {
                if let Some(spec) = options.get_mut(flag) {
                    spec["output_formats"] = json!(["tsv", "jsonl"]);
                    spec["output_fields"] = json!(fields);
                    spec["includes_strand"] = true.into();
                }
            }
        }
    }
    spec["options"] = options.into();
    spec["positionals"] = positionals.into();
    spec["conflicts"] = conflicts.into();
    spec["groups"] = cmd
        .get_groups()
        .filter_map(|group| {
            let required = group.is_required_set();
            // Clap requires mutable access for is_multiple, even on a built group.
            let multiple = group.clone().is_multiple();
            if multiple && !required {
                return None;
            }
            let members: Vec<_> = cmd
                .get_arguments()
                .filter(|arg| !arg.is_hide_set() && group.get_args().any(|id| id == arg.get_id()))
                .map(name)
                .collect();
            (!members.is_empty())
                .then(|| json!({"members": members, "required": required, "multiple": multiple}))
        })
        .collect();
    spec
}

pub fn write(out: &mut impl Write, command: Option<&str>, action: Option<&str>) -> io::Result<()> {
    // Resolve arity, groups and inherited options without Clap's synthetic help tree.
    let mut cli = Cli::command().disable_help_subcommand(true);
    cli.build();
    let commands: Map<_, _> = cli
        .get_subcommands()
        .filter(|cmd| !cmd.is_hide_set() && command.is_none_or(|n| cmd.get_name() == n))
        .filter(|cmd| action.is_none_or(|name| cmd.find_subcommand(name).is_some()))
        .map(|cmd| {
            let mut description = describe(cmd, false);
            let actions: Map<_, _> = cmd
                .get_subcommands()
                .filter(|sub| !sub.is_hide_set() && action.is_none_or(|n| sub.get_name() == n))
                .map(|sub| (sub.get_name().to_owned(), describe(sub, false)))
                .collect();
            if !actions.is_empty() {
                description["commands"] = actions.into();
            }
            (cmd.get_name().to_owned(), description)
        })
        .collect();
    if let Some(name) = command
        && commands.is_empty()
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            match action {
                Some(a) => format!("unknown command '{name} {a}'"),
                None => format!("unknown command '{name}'"),
            },
        ));
    }
    let mut schema = describe(&cli, true);
    schema["schema_version"] = 1.into();
    schema["name"] = cli.get_name().into();
    schema["version"] = cli.get_version().into();
    schema["commands"] = commands.into();
    schema["exit_codes"] = json!({
        "0": "Success: literal result, completed batch (even all misses), selected records or CLI information. Broken pipes count as success.",
        "1": "Literal pair missed the cutoff or no records were selected.",
        "2": "Argument, input, computation or output error. Partial output is possible."
    });
    serde_json::to_writer(&mut *out, &schema)?;
    out.write_all(b"\n")
}
