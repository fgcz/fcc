# FCC - [FGCZ](https://www.fgcz.ethz.ch) Converter Control

FCC is a minimalistic, rule-based workflow engine that converts instrument
files (e.g. Thermo `.RAW` files) into other formats.

In each round, FCC

1. reads the conversion rules from an XML configuration,
2. crawls the file system for instrument files,
3. matches each file against the rules, and
4. for each match whose converted file does not exist yet, runs the converter
   command (`--exec`) or writes it to a batch file to run later manually.

Properties:

- generic: any command line converter can be used
- follows the FGCZ hierarchical storage granularity: project, omics,
  instrument, user, and time range
- runs on several platforms and hosts; each host runs the converters
  assigned to it
- configured through an XML file: a new converter is a new tag in the XML
  file, no code change needed
- logs through syslog

## Install

1. Use Python 3.7 or higher.
2. On UNIX, `fcc_run_linux.py` uses the `fcc.py` next to it.
   On Microsoft OS, `fcc_run_windows.py` uses the `fcc` module of
   [PyFGCZ](https://pypi.org/project/PyFGCZ/): `pip3 install PyFGCZ`.
3. Adapt the crawl pattern (root directory and instruments) in
   `fcc_run_linux.py` or `fcc_run_windows.py` to your setup.

## Synopsis

### On Microsoft OS

```
python fcc_run_windows.py --output __runme.bat --ncpu 2 --exec
```

### On UNIX

```sh
python3 fcc_run_linux.py --output out-20150824.bash --ncpu 1 --exec --loop
```

On UNIX, only one FCC can run at a time. This is ensured by the pid file
`fcc.pid` in the temp directory, which is removed when FCC exits.

### Arguments

- `--output <file>`: write the converter commands to this batch file
  (only without `--exec`; default: `__<YYYYmmdd-HHMMSS>-runme.bat`)
- `--exec`: run the converter commands
- `--loop`: start a new round 600 seconds after each round
- `--ncpu <n>`: number of converter commands running in parallel
  (default with `--exec`: number of CPUs minus one)
- `--hostname <host>`, `--pattern <pattern>`: accepted, but currently not
  used; FCC always selects the converters by the real hostname
- `--help`: show the arguments

## Directory naming convention

FCC only considers files stored following the FGCZ naming convention:

```
<root>/p<project>/<Proteomics|Metabolomics>/<INSTRUMENT>_<n>/<user>_<YYYYMMDD>[_<description>]/<file>.<ext>
```

for example

```
/srv/www/htdocs/Data2San/p195/Proteomics/LTQ_1/ebrunner_20081028_description/meta_info_for_exp.RAW
```

The instrument name consists of upper-case letters and digits, the user
name of lower-case letters only, and the date has to be in this century.

A file is only considered if it is

- older than `min_time_diff` (`fcc_run_linux.py`: one hour) and at least
  five minutes old, so the instrument is no longer writing it,
- younger than `max_time_diff` (`fcc_run_linux.py`: six months), and
- bigger than 100 KiB; directories (e.g. Waters `.raw` or Bruker `.d`
  folders) are considered regardless of their size.

## Configuration

FCC reads its configuration from the URL in the `config_url` parameter
(default: `http://fgcz-ms.uzh.ch/config/fcc_config.xml`) at the beginning of
each round, so changes are applied without a restart.
[The current FGCZ configuration can be found here.](http://fgcz-data.uzh.ch/config/fcc_config.xml)

Example; FCC only looks at the `<converter>` and `<rule>` elements, so the
names of the enclosing elements do not matter:

```xml
<fccConfig>
  <converterList>
    <converter converterID='000'
      converterDir='mgf__low_res_MS2_iTRAQ'
      converterCmd='cscript "C:\FGCZ\fgcz-proteomics\stage\mascot_distiller\fgczRaw2Mgf.vbs"'
      converterOptions='"C:\FGCZ\fgcz-proteomics\stage\generalRawFileConverterRobot\MascotDistillerOPTs\Orbitrap_low_res_MS2_iTRAQ.opt"'
      toFileExt='.mgf'
      hostname='fgcz-s-034'>
    </converter>
  </converterList>

  <controllerRuleSet>
    <rule converterID='000'
      project='p103'
      omics='Proteomics'
      user=''
      instrument='ORBI_2'
      beginDate='20080901'
      endDate='20990101'
      keyword='iTRAQ'>
    </rule>
  </controllerRuleSet>
</fccConfig>
```

### `<converter>`: how to convert

| attribute          | required | meaning                                                              |
|--------------------|----------|----------------------------------------------------------------------|
| `converterID`      | yes      | id referenced by the rules                                           |
| `converterDir`     | yes      | output directory, next to the input file                             |
| `converterCmd`     | yes      | converter command                                                    |
| `toFileExt`        | yes      | extension of the converted file                                      |
| `converterOptions` | no       | options, passed before the input and output file                     |
| `fromFileExt`      | no       | extension of the input files; default `.RAW`, case-sensitive         |
| `hostname`         | yes (*)  | short names of the hosts running this converter, e.g. `fgcz-s-034`; without it, the converter is never used |

(*) Optional in the XML, but a converter without `hostname` is never used.

### `<rule>`: which files to convert

All attributes are required. A rule applies to a file if all of the
following hold:

| attribute              | condition                                                      |
|------------------------|----------------------------------------------------------------|
| `converterID`          | selects the converter; the rule is skipped if it is unknown    |
| `project`              | equal to the project, e.g. `p103`, or empty                    |
| `omics`                | equal to `Proteomics` or `Metabolomics`                        |
| `instrument`           | equal to the instrument, e.g. `ORBI_2`, or empty               |
| `user`                 | equal to the user, or empty                                    |
| `beginDate`, `endDate` | the date of the file is within, both included; format `YYYYMMDD` |
| `keyword`              | regular expression found in the file path; empty matches all   |

In addition, the extension of the file has to be the converter's
`fromFileExt`, and the short name of the host running FCC has to be found
in the converter's `hostname`.

For each matching rule, FCC builds the command

```
<converterCmd> <converterOptions> <input file> <directory of input file>/<converterDir>/<input name><toFileExt>
```

and runs it (with `--exec`, after creating `converterDir`) or writes it to
the batch file, unless the converted file already exists. Each command is
handled only once per FCC run. Files whose path already contains the
`converterDir` are not converted again.

## Using FCC from Python

```python
import fcc

converter_control = fcc.Fcc()
converter_control.set_parameter('crawl_pattern', ['/srv/www/htdocs/Data2San/',
                                                  r'p[0-9]{2,4}',
                                                  r'(Proteomics|Metabolomics)',
                                                  r'(LUMOS|FUSION)_[0-9]',
                                                  r'[a-z]{2,18}_[0-9]{8}(_[-a-zA-Z0-9_]{0,100}){0,1}',
                                                  r'[-a-zA-Z0-9_]+.(raw|RAW)'])
converter_control.set_parameter('output_file', 'runme.bat')
converter_control.run()
```

The crawl pattern is the root directory followed by one regular expression
per directory level. All parameters, classes, and functions are documented
in the docstrings, see `pydoc fcc`.

## Development

- `mypy --strict fcc.py fcc_run_linux.py` passes.
- Changes are listed in [NEWS.md](NEWS.md).

### Classes in `fcc.py`

```
┌───────────────────────────────────┐
│ Fcc                               │
├───────────────────────────────────┤
│ parameters         : dict         │
│ hostname           : str          │
│ rules              : list[Rule]   │
│ pool               : Pool         │
│ processed_commands : dict         │
│ round_number       : int          │
│ round_start        : float        │
│ matched_files      : int          │
│ rule_matches       : Counter      │
│ rule_new_commands  : Counter      │
│ last_finished      : int          │
├───────────────────────────────────┤
│ set_parameter()  (alias set_para) │
│ read_config()                     │
│ process()                         │
│ print_status()                    │
│ run()                             │
└────────┬─────────────────┬────────┘
         │ run() creates   │ run() creates,
         │ (local)         │ kept in self.pool
         ▼                 ▼
┌──────────────────┐  ┌──────────────────────┐
│ FgczCrawler      │  │ multiprocessing.Pool │
├──────────────────┤  ├──────────────────────┤
│ patterns         │  │ workers run          │
│ regexes          │  │ execute_command()    │
│ min_time_diff    │  └──────────────────────┘
│ max_time_diff    │
│ min_size         │
├──────────────────┤
│ crawl()          │
│ _walk()          │
└──────────────────┘
```

`Rule` is not a class but an alias for `Dict[str, str]`.

## TODO

- provide a command line argument for the log file name and the syslog
  server (currently hard-coded in `fcc.create_logger`)
- unit tests
- ensure that no process is killed by CTRL-C: wait for the pool at the
  right position in the code when CTRL-C is pressed, or at least give a
  warning
- use `--hostname` and `--pattern`
- update `fcc_run_windows.py` like `fcc_run_linux.py`

## Authors

Simon Barkow-Oesterreicher <simon@uberchord.com> and Christian Panse <cp@fgcz.ethz.ch>

## Maintainer

Christian Panse <cp@fgcz.ethz.ch>

## Reference

Barkow-Oesterreicher S, Türker C, Panse C (2013). FCC – An automated
rule-based processing tool for life science data. *Source Code Biol Med* 8:3.
<https://doi.org/10.1186/1751-0473-8-3>
