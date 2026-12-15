# fcc NEWS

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
