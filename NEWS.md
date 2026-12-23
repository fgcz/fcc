# fcc NEWS

## 2026-12-23

- With `--loop`, `fcc.py` prints a status after each round: age limits and
  other settings, applied rules, and the number of submitted, finished and
  pending jobs.

## 2026-12-15

### Type annotations

- `fcc.py` is fully type annotated; `mypy --strict fcc.py` passes.
- Uses `typing.List`/`Dict`/`Optional`, so it still runs on Python 3.7.
- Shebang is now `#!/usr/bin/env python3`; the `# -*- coding: latin1 -*-`
  line was removed (the file is pure ASCII).

### Pythonic names

All functions, methods, attributes and local variables in `fcc.py` use
snake_case with more meaningful names.

| old                                          | new                                      |
|----------------------------------------------|------------------------------------------|
| `FgczCrawl`, `.dfs_()`, `.run` (property)    | `FgczCrawler`, `._walk()`, `.crawl()`    |
| `myExecWorker0`                              | `execute_command`                        |
| `parseConfig`                                | `parse_config`                           |
| `getDetailsFromFilePath`                     | `get_file_details`                       |
| `matchFileToRules`                           | `match_file_to_rules`                    |
| `createSystemBatch`                          | `build_command`                          |
| `walkOnError`                                | `on_walk_error`                          |
| `Fcc.set_para`                               | `Fcc.set_parameter`                      |
| `Fcc.myHostname`                             | `Fcc.hostname`                           |
| `Fcc.rulesList`                              | `Fcc.rules`                              |
| `Fcc.processedCmdMD5Dict`                    | `Fcc.processed_commands`                 |

Parameter keys:

| old             | new              |
|-----------------|------------------|
| `myOutputFile`  | `output_file`    |
| `myPattern`     | `pattern`        |
| `sleepDuration` | `sleep_duration` |
| `nCPU`          | `ncpu`           |

Backward compatibility: `set_para` is kept as an alias of `set_parameter`
and accepts the old parameter keys, so `fcc_run_linux.py` and
`fcc_run_windows.py` work unchanged. The rule keys (`converterDir`,
`fromFileExt`, ...) are unchanged because they are the attribute names of
`fcc_config.xml`. Log messages are unchanged.

### Documentation

- Every class, method and function in `fcc.py` has a docstring in
  reStructuredText (Sphinx) style with `:param:`, `:return:` and
  `:raises:`; module constants and `Fcc` attributes are documented with
  `#:` comments.
- The docstrings describe the XML configuration format (`parse_config`),
  the rule matching criteria (`match_file_to_rules`), the FGCZ path naming
  convention (`get_file_details`), the crawler filters (`FgczCrawler`) and
  all `Fcc` parameters, with examples.
- The module docstring has a one-line summary, and SYNOPSIS now shows how
  to call `fcc_run_linux.py` and `fcc_run_windows.py` and how to use the
  module from Python.
- The module docstring cites the FCC paper:
  Barkow-Oesterreicher S, Türker C, Panse C. FCC - An automated rule-based
  processing tool for life science data. Source Code Biol Med. 2013;8(1):3.
  <https://doi.org/10.1186/1751-0473-8-3>

### README.md

- Updated for Python 3 (the examples used Python 2.7) and the current
  scripts (`fcc_run.py` does not exist).
- Documents all arguments and their defaults, the FGCZ directory naming
  convention, the file age and size filters, all `<converter>` and
  `<rule>` attributes, how rules are matched and commands are built, the
  `config_url` parameter, and how to use FCC from Python.
- `--hostname` and `--pattern` are documented as currently not used.
- Corrected reference with DOI link; fixed headings and typos; removed the
  done TODO "write a pid file".

### Bug fixes

- Creating the worker pool failed (exit with "could not create pool")
  unless `--ncpu` was given, because the default was stored as `nCPU` but
  read as `ncpu`. Without `--ncpu` the pool now uses the number of CPUs
  minus one in `--exec` mode.
- A missing crawl root crashed with `TypeError` instead of logging
  "does not exsist", because the parameter dict was called like a function.
- The crawler crashed if a directory could not be listed; it now skips
  that directory.
- If the XML config could not be parsed, the loop crashed on `len(None)`;
  it now continues with no rules.
- The "completed" log line of a job could fail after an `OSError`
  because the start/stop times were not yet set.

### Other changes

- `Fcc.parameters` is now per instance instead of a class attribute
  shared by all `Fcc` objects.
- The SIGINT handler and the hostname lookup now happen when an `Fcc`
  is created, no longer at module import.
- Regex patterns are raw strings (no more invalid escape warnings); the
  compiled patterns are unchanged.
- Removed dead code: the unused `countDict`, unused class attributes
  (`myRootDir`, `myProcessId`, `matchingRules`, `converterOutputs`) and
  commented-out debug code.
- Copyright updated to 2008-2026; HISTORY in the module docstring has an
  entry for this refactoring.

### fcc_run_linux.py

Same command line options as before (`--output`, `--exec`, `--loop`,
`--pattern`, `--hostname`, `--ncpu`, `--help`).

- The pid file is no longer left behind when fcc exits early (`--help`,
  unknown option, missing crawl root, broken config, ...); a leftover pid
  file blocked every following start. It is now created only after the
  options are parsed and is always removed (`try/finally`).
- The pid file is created atomically (`O_EXCL`), so two runs starting at
  the same time can no longer both start.
- `--help` and `-h` crashed with `NameError: usage`; option parsing now
  uses `argparse`, which also checks that `--ncpu` is an integer.
- No more misleading "creating ... failed" message when the pid file
  already exists.
- Shebang `#!/usr/bin/env python3`, raw-string regex patterns, type
  annotations (`mypy --strict` passes), and the new parameter names
  (`set_parameter`, `output_file`, `pattern`).
- The previously declared short options `-o`, `-e`, `-p`, `-l` were never
  handled and are gone; only `-h` remains.

### Known issues

- `--hostname` is stored but not used; matching always uses the real
  hostname.
- `--pattern` is stored but not applied to the crawled files.
- `fcc_run_windows.py` was not updated: `--help`, `-h` and unknown options
  crash with `NameError: usage`, and `--hostname` only sets an unused
  local variable.
