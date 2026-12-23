#!/usr/bin/env python3

# $HeadURL: http://fgcz-svn.uzh.ch/repos/fgcz/stable/proteomics/fcc/fcc.py $
# $Id: fcc.py 7518 2015-05-27 15:20:12Z cpanse $
# $Date: 2015-05-27 17:20:12 +0200 (Wed, 27 May 2015) $
# $Author: cpanse $


# Copyright 2008-2026
# Christian Panse <cp@fgcz.ethz.ch>
# Simon Barkow-Oesterreicher 
# Witold Eric Wolski <wew@fgcz.ethz.ch>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

"""
fgcz converter control (fcc): convert instrument files according to XML configured rules.

NAME
    (f)gcz (c)onverter (c)ontrol

SYNOPSIS
    on Microsoft OS
        python fcc_run_windows.py [--output FILE] [--exec] [--loop] [--ncpu N]

    on UNIX
        fcc_run_linux.py [--output FILE] [--exec] [--loop] [--ncpu N]

    arguments:
    --output writes a batch file to run later manually
    --exec automatically triggers the execution of the generated converter commands
    --loop the FCC automatically restarts after it has finished one crawling round
    --ncpu number of worker processes used by --exec

    as a module:
        import fcc
        converter_control = fcc.Fcc()
        converter_control.set_parameter('output_file', 'runme.bat')
        converter_control.run()


DESCRIPTION
    fcc is a minimalistic workflow engine.
    The specification/properties of the program are as follow:

    o converting instrument files (e.g. RAW-files) to all kinds of formats
    o being generic
    o follows fgcz granularity: project, user, instrument, time range
    o multi platform, host, task
    o configurable through xml file which means new converter by new tag in xml file NO CODE CHANGE!
    o std and error logging

AUTHOR
    Simon Barkow-Oesterreicher and Christian Panse <cp@fgcz.ethz.ch>

REFERENCE
    Barkow-Oesterreicher S, Türker C, Panse C.
    FCC - An automated rule-based processing tool for life science data.
    Source Code for Biology and Medicine. 2013;8(1):3.
    https://doi.org/10.1186/1751-0473-8-3 (PMID: 23311610)

HISTORY
    2008-10-28 2008 (SB)
    2008-10-29 2008 (CP)
    2008-10-30 (CP) revision 847
    2008-11-01 (CP) revision 863
    2088-11-03 (SB) revision 868; changed svn repo
    2010-08-10 (CP) http://fgcz-svn.uzh.ch/viewvc/fgcz/stable/proteomics/fcc/fcc.py?revision=857&view=markup
    2011-01-07 (CP) http://fgcz-svn.uzh.ch/viewvc/fgcz/stable/proteomics/fcc/fcc.py?revision=1293&view=markup
    2011-01-10 (CP,SB) refactoring fileDetails
    2011-01-11 (CP) reading only one config file
    2011-04-08 (CP)
        added --pattern option; now, e.g., we can run one fcc job for each instrument
        added --looping
    2011-07-16 added worker pool (CP)
    2011-07-21 added hostname setting for simulation run (CP)
    2012-06-07 use python logging module (CP)
    2012-06-08 check if a cmd has already run; do avoid running missconfigured task more than one time (CP)
    2012-06-18 changed from map to map_async (CP)
    2012-06-19 cleaning the code (CP) revision 3423
    2012-06-28 switched to os.walk for the crawler methode (CP)
    2012-12-04 handles dirs as files, e.g. conversion of waters.com instruments raw folders (SB,CP)
    2015-07-07 on github.com
    2019-08-23 python3 / file time / report pending jobs in queue 
    2026-12-15 refactor using Claude Opus 5.5
"""
__version__ = "https://github.com/fgcz/PyFGCZ"

import os
from urllib.request import urlopen
import signal
import socket
import subprocess
import time
import sys
import re
import xml.dom.minidom
import multiprocessing
import multiprocessing.pool
import logging
import logging.handlers
import hashlib
import tempfile
from collections import Counter
from types import FrameType
from typing import Any, Dict, List, Optional, Tuple

#: A converter rule (see :func:`parse_config`) or the details of a file
#: (see :func:`get_file_details`): attribute name -> value.
Rule = Dict[str, str]

#: Name of the pid file in :func:`tempfile.gettempdir`, which marks a running fcc.
PID_FILE_NAME = "fcc.pid"

def create_logger(name="fcc", address=("130.60.193.35", 514)):
    """
    Create a logger that sends its records to a syslog server.

    :param name: name of the logger.
    :param address: ``(host, port)`` of the syslog server (UDP).
    :return: the configured logger.
    """
    syslog_handler = logging.handlers.SysLogHandler(address=address)
    formatter = logging.Formatter('%(name)s %(message)s')
    syslog_handler.setFormatter(formatter)

    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.addHandler(syslog_handler)

    return logger


#: The module logger; all messages go to syslog.
logger = create_logger()


class FgczCrawler:
    """
    Find instrument files by walking the FGCZ directory tree.

    The tree is walked level by level: ``patterns[0]`` is the root directory,
    and an entry on level *i* below the root is only considered if its name
    matches the regular expression ``patterns[i]``. Of the entries found,
    only those are returned whose ctime is more than ``min_time_diff`` and
    less than ``max_time_diff`` seconds ago, and which are files bigger than
    ``min_size`` bytes or directories (e.g. Waters ``.raw`` or Bruker ``.d``
    folders).

    Example::

        crawler = FgczCrawler(patterns=['/srv/www/htdocs/Data2San',
                                        r'p[0-9]{3,4}',
                                        r'Proteomics|Metabolomics',
                                        r'LUMOS_[0-9]',
                                        r'[a-z]{3,18}_[0-9]{8}(_[-a-zA-Z0-9_]+){0,1}',
                                        r'[-a-zA-Z0-9_]+.(raw|RAW)$'])
        files = crawler.crawl()
    """

    #: Root directory and one regular expression per directory level,
    #: used if no patterns are given.

    DEFAULT_PATTERNS = [r'/srv/www/htdocs/Data2San',
                        r'p[0-9]{3,4}',
                        r'Proteomics|Metabolomics',
                        r'(FUSION|G2HD|GCT|ORBI|QEXACTIVE|QEXACTIVEHF|QTOF|QTRAP|T100|TOFTOF|TRIPLETOF|TSQ|VELOS)_[0-9]',
                        r'[a-z]{3,18}_[0-9]{8}(_[-a-zA-Z0-9_]+){0,1}',
                        r'[-a-zA-Z0-9_]+.(raw|RAW|wiff|wiff\.scan)$']

    def __init__(self, patterns: Optional[List[str]] = None, max_time_diff: Optional[int] = None,
                 min_time_diff: int = 300) -> None:
        """
        :param patterns: root directory followed by one regular expression per
            directory level; defaults to :attr:`DEFAULT_PATTERNS`.
        :param max_time_diff: maximal age of a file in seconds; defaults to five weeks.
        :param min_time_diff: minimal age of a file in seconds; younger files
            might still be written by the instrument.
        """
        self.patterns: List[str] = patterns if patterns is not None else self.DEFAULT_PATTERNS
        self.regexes = [re.compile(pattern) for pattern in self.patterns]

        self.min_time_diff = min_time_diff
        self.max_time_diff = max_time_diff if max_time_diff is not None else 60 * 60 * 24 * 7 * 5  # five weeks
        self.min_size = 100 * 1024  # 100K Bytes

    def _walk(self, path: str, depth: int) -> List[str]:
        """
        Recursively collect the entries below ``path``.

        :param path: directory to list; if it cannot be listed, it is skipped.
        :param depth: index of the pattern the entries of ``path`` have to match.
        :return: the entries that pass the name, age and size filters.
        """
        found: List[str] = []

        try:
            file_list0 = os.listdir(path)
        except:
            print (path)
            raise("can not list dir")

        file_list1 = list(filter(self.regex_list[idx].match, file_list0))

        for f in file_list1:
            new_path = os.path.normpath("{0}/{1}".format(path, f))
            if os.path.isdir(new_path) and idx < len(self.regex_list) - 1:
                res.extend(self.dfs_(new_path, idx + 1))
            elif os.path.exists(new_path):
                res.append(new_path)
        
        
	#logger.info("min_time_diff={}".format(self.para['min_time_diff']))
        res = list(filter(lambda f: os.path.isfile(f) or os.path.isdir(f), res))
        try:
            res = list(filter(lambda f: time.time() - os.path.getctime(f) > self.para[
                     'min_time_diff'] and time.time() - os.path.getctime(f) < self.para['max_time_diff'], res))
        except:
            print("DEBUG filter1: {}".format(sys.exc_info()[0]))
            raise

        try:
            found = [f for f in found if os.path.getsize(f) > self.min_size or os.path.isdir(f)]
        except:
            print("DEBUG filter2: {}".format(sys.exc_info()[0]))
            raise

        return found

    def crawl(self) -> List[str]:
        """
        Walk the whole tree, starting at ``patterns[0]``.

        :return: paths of the files and directories found.
        """
        start_time = time.time()
        logger.info("crawling for files ...")
        files = self._walk(os.path.normpath(self.patterns[0]), 1)
        logger.info("crawling done|time={0:.2f} seconds|#files={nf}.".format(time.time() - start_time, nf=len(files)))

        return files


def signal_handler(signum: int, frame: Optional[FrameType]) -> None:
    """
    Remove the pid file and exit; installed as SIGINT handler.

    :param signum: number of the received signal.
    :param frame: current stack frame.
    :raises SystemExit: always, with exit code 1.
    """
    pid_file = "{0}/{1}".format(tempfile.gettempdir(), PID_FILE_NAME)

    if os.path.isfile(pid_file):
        try:
            os.remove(pid_file)
            logger.info("removed pid file '{}'.".format(pid_file))
        except OSError:
            pass

    logger.error("sys exit 1; signal={0}; frame={1}".format(signum, frame))
    sys.exit(1)


def execute_command(command: str) -> List[str]:
    """
    Run a converter command line in a shell and wait until it is done.

    Executed by the worker processes of :attr:`Fcc.pool`; start, end and
    runtime are logged.

    :param command: shell command line, see :func:`build_command`.
    :return: ``[command]``, passed to the ``map_async`` callback.
    """
    signal.signal(signal.SIGINT, signal_handler)
    pid = "-1"
    start_time = stop_time = time.time()
    try:
        logger.info("exec|cmd='" + command + "'")
        start_time = time.time()
        process = subprocess.Popen(command, shell=True)
        pid = str(process.pid)
        process.wait()
        stop_time = time.time()
        process.terminate()
    except OSError as e:
        logger.warning("exception|pid=" + pid + "|OSError=" + str(e))
    logger.info(
        "completed|pid=" + pid + "|time=" + str(stop_time - start_time) + "|cmd='" + command + "'")
    return [command]


def on_walk_error(error: OSError) -> None:
    """
    Log ``error`` and exit; meant as ``onerror`` callback of :func:`os.walk`
    (currently not used).

    :param error: the error raised while walking.
    :raises SystemExit: always, with exit code 1.
    """
    logger.error(error)
    print(error)
    sys.exit(1)


def parse_config(config_doc: xml.dom.minidom.Document) -> List[Rule]:
    """
    Parse the fcc XML configuration into a list of rules.

    A ``<converter>`` element defines how to convert: it requires
    ``converterID``, ``converterDir``, ``converterCmd`` and ``toFileExt``;
    ``converterOptions``, ``fromFileExt`` (default ``.RAW``) and ``hostname``
    are optional. A ``<rule>`` element defines which files are converted by
    which converter: it requires ``converterID``, ``project``, ``omics``,
    ``instrument``, ``user``, ``beginDate``, ``endDate`` and ``keyword``.
    Each rule is completed with the attributes of its converter. Incomplete
    elements and rules of unknown converters are skipped.

    Example::

        <converter converterID="mgf" converterDir="mgf" converterCmd="conv.exe"
                   toFileExt=".mgf" hostname="fgcz-s-021"/>
        <rule converterID="mgf" project="p1000" omics="Proteomics" instrument=""
              user="" beginDate="20200101" endDate="20301231" keyword=""/>

    :param config_doc: the parsed XML configuration.
    :return: the rules; their keys are the XML attribute names.
    """
    logger.info("parsing xml")
    converters: Dict[str, Rule] = {}
    rules: List[Rule] = []

    for element in config_doc.getElementsByTagName("converter"):
        converter: Rule = {}
        try:
            # hard constraints
            for attribute in ("converterID", "converterDir", "converterCmd", "toFileExt"):
                converter[attribute] = element.attributes[attribute].value

            # soft constraints
            for attribute in ("converterOptions", "fromFileExt", "hostname"):
                try:
                    converter[attribute] = element.attributes[attribute].value
                except KeyError:
                    converter[attribute] = ".RAW" if attribute == "fromFileExt" else ""
            converters[converter["converterID"]] = converter
        except:
            logger.debug("skipping one converter config tag {0} ...".format(element))
            continue

    for element in config_doc.getElementsByTagName("rule"):
        rule: Rule = {}
        try:
            converter = converters[element.attributes['converterID'].value]
            for attribute in ("converterDir", "converterCmd", "converterOptions", "toFileExt", "fromFileExt", "hostname"):
                rule[attribute] = converter[attribute]

            # hard constraints
            for attribute in ("project", "omics", "instrument", "user", "beginDate", "endDate", "keyword"):
                rule[attribute] = element.attributes[attribute].value

            rules.append(rule)
        except:
            logger.debug("skipping rule config tag {0} ...".format(element))
            continue

    return rules


#: Extracts project, omics, instrument, user, date and extension from a file path,
#: see :func:`get_file_details`.
FILE_PATH_REGEX = re.compile(
    r".*(p[0-9]+)[\\/](Metabolomics|Proteomics)[\\/]([A-Z0-9]+_[0-9]+)[\\/]([a-z]+)_(20[0-9][0-9][01][0-9][0123][0-9])[-0-9a-zA-Z_\/\.\\]*(\.[a-zA-Z0-9]+)$")


def get_file_details(file_path: str) -> Rule:
    """
    Extract project, omics, instrument, user and date from a file path.

    The path has to follow the FGCZ naming convention, e.g.::

        /p195/Proteomics/LTQ_1/ebrunner_20081028_description/meta_info_for_exp.RAW

    gives ``project='p195'``, ``omics='Proteomics'``, ``instrument='LTQ_1'``,
    ``user='ebrunner'``, ``date='20081028'`` and ``extension='.RAW'``.

    :param file_path: path of an instrument file.
    :return: the details plus ``file_path``, or an empty dict if the path does
        not follow the naming convention.
    """
    details: Rule = {}

    match = FILE_PATH_REGEX.match(file_path)

    if match:
        details["project"] = match.group(1)
        details["omics"] = match.group(2)
        details["instrument"] = match.group(3)
        details["user"] = match.group(4)
        details["date"] = match.group(5)
        details["extension"] = match.group(6)
        details["file_path"] = file_path
    return details


def match_file_to_rules(file_details: Rule, rules: List[Rule], hostname: Optional[str] = None) -> List[Rule]:
    """
    Return the rules that apply to a file.

    A rule applies if

    - ``project``, ``instrument`` and ``user`` are equal, or empty in the rule,
    - ``omics`` and the file extension (``fromFileExt``) are equal,
    - the date is within ``beginDate`` and ``endDate``; the dates are compared
      as strings, so they have to be in YYYYMMDD format,
    - the path matches ``keyword`` (regular expression),
    - ``hostname`` is found (regular expression search) in the rule's hostname.

    Rules whose ``converterDir`` is already part of the path are skipped, so
    converted files are not converted again. Empty files and files younger
    than 300 seconds match no rule.

    :param file_details: details of the file, see :func:`get_file_details`.
    :param rules: rules, see :func:`parse_config`.
    :param hostname: short name of this host; defaults to the local hostname.
    :return: the matching rules.
    """
    matched_rules: List[Rule] = []
    if hostname is None:
        hostname = socket.gethostbyaddr(socket.gethostname())[0].split('.')[0]
    try:
        file_path = file_details["file_path"]

        if os.path.isfile(file_path) and os.path.getsize(file_path) == 0:
            logger.debug("skipping" + file_path + "because of file size is 0.")
            return matched_rules

        age = time.time() - os.path.getctime(file_path)

        # TODO(cp): should be a variable
        if age < 300:
            logger.warning(
                "skipping " + file_path + " because of mtime difference=" + str(age) + "[sec].")
            return matched_rules
    except:
        return matched_rules

    for rule in rules:
        try:
            keyword_regex = re.compile(".*{0}.*".format(rule["keyword"]))
            converter_dir_regex = re.compile(".*{0}.*".format(rule["converterDir"]))

            if (((file_details["project"] == rule["project"]) or ('' == rule["project"])) and
                (file_details["omics"] == rule["omics"]) and
                ((file_details["instrument"] == rule["instrument"]) or ('' == rule["instrument"])) and
                ((file_details["user"] == rule["user"]) or ('' == rule["user"])) and
                (file_details["date"] >= rule["beginDate"]) and
                (file_details["date"] <= rule["endDate"]) and
                (file_details["extension"] == rule["fromFileExt"]) and
                bool(keyword_regex.match(file_path)) and
                    bool(re.search(hostname, rule["hostname"]))):

                if converter_dir_regex.match(file_path):
                    logger.debug("skipping '" + file_path + "' because of recursion warning." +
                                 rule["converterDir"] + " is already in the path.")
                    continue

                matched_rules.append(rule)
        except:
            pass
    return matched_rules


def build_command(input_file: str, output_file: str, rule: Rule) -> str:
    """
    Build the converter command line
    ``<converterCmd> <converterOptions> <input_file> <output_file>``.

    :param input_file: path of the instrument file.
    :param output_file: path of the converted file.
    :param rule: matching rule, see :func:`match_file_to_rules`.
    :return: the command line.
    """
    return "{0} {1} {2} {3}".format(rule["converterCmd"], rule["converterOptions"], input_file, output_file)


def describe_rule(rule: Rule) -> str:
    """
    Describe a rule in one line for the status, see :meth:`Fcc.print_status`.

    :param rule: a rule, see :func:`parse_config`.
    :return: converter, file extensions, date range and filters; empty filters are shown as ``*``.
    """
    filters = " ".join("{0}={1}".format(key, rule[key] or "*")
                       for key in ("project", "omics", "instrument", "user", "keyword"))
    return "{0} ({1} -> {2}) {3} dates={4}-{5}".format(rule["converterDir"], rule["fromFileExt"], rule["toFileExt"],
                                                       filters, rule["beginDate"], rule["endDate"])


def usage() -> None:
    """Print usage information (not implemented)."""
    pass


class Fcc:
    """
    The fgcz converter control.

    Each round of :meth:`run` reads the rules from ``config_url``, crawls the
    file system with :class:`FgczCrawler`, and matches each file against the
    rules. For each match whose converted file does not exist yet, the
    converter command is submitted to a worker pool (``exec`` mode) or
    written to a batch file to run later manually.

    Parameters, set with :meth:`set_parameter`:

    ``config_url``
        URL of the XML configuration, see :func:`parse_config`.
    ``crawl_pattern``
        root directory and one regular expression per directory level,
        see :class:`FgczCrawler`.
    ``min_time_diff``, ``max_time_diff``
        minimal and maximal age of a file in seconds.
    ``exec``
        if True, run the converter commands; otherwise write them to
        ``output_file``.
    ``output_file``
        batch file; defaults to ``__<YYYYmmdd-HHMMSS>-runme.bat``.
    ``ncpu``
        number of worker processes; defaults to the number of CPUs minus one
        in ``exec`` mode.
    ``loop``
        if True, repeat every ``sleep_duration`` seconds and print a status
        after each round, see :meth:`print_status`.
    ``sleep_duration``
        seconds to wait between two rounds.
    ``pattern``, ``hostname``
        stored, but currently not used.

    Example::

        converter_control = Fcc()
        converter_control.set_parameter('crawl_pattern', ['/srv/www/htdocs/Data2San', ...])
        converter_control.set_parameter('output_file', 'runme.bat')
        converter_control.run()
    """
    parameters = {'config_url': "http://fgcz-ms.uzh.ch/config/fcc_config.xml",
                 'crawl_pattern': ['/srv/www/htdocs/Data2San/',
                        'p[0-9]{2,5}', 'Metabolomics',
                        '(GCT)_[0-9]',
                        '[a-z]{3,18}_[0-9]{8}(_[-a-zA-Z0-9_]{0,100}){0,1}',
                        '[-a-zA-Z0-9_]+.(raw|RAW|wiff|wiff\.scan)'],
                 'nCPU': None,
                 'max_time_diff': 60 * 60 * 24 * 7 * 4,
                 'sleepDuration': 600,
                 'min_time_diff': 300,
                 'loop': False,
                 'exec': False}

    myProcessId = os.getpid()
    myHostname = "{0}".format(socket.gethostbyaddr(socket.gethostname())[0].split('.')[0])

    signal.signal(signal.SIGINT, signal_handler)
    myRootDir = None
    myOutputFile = None
    myPattern = ".*"
    matchingRules = list()
    converterOutputs = list()

    # to save MD5 of all considered commandline
    processedCmdMD5Dict = dict()

    # old parameter names (still used by fcc_run_*.py) -> current names
    LEGACY_PARAMETER_NAMES = {'myOutputFile': 'output_file',
                              'myPattern': 'pattern',
                              'sleepDuration': 'sleep_duration',
                              'nCPU': 'ncpu'}

    def __init__(self) -> None:
        """Set the default parameters and install :func:`signal_handler` for SIGINT."""
        logger.info("fcc started ...")
        signal.signal(signal.SIGINT, signal_handler)

        self.parameters: Dict[str, Any] = {
            'config_url': "http://fgcz-ms.uzh.ch/config/fcc_config.xml",
            'crawl_pattern': [r'/srv/www/htdocs/Data2San/',
                              r'p[0-9]{2,4}', r'Metabolomics',
                              r'(GCT)_[0-9]',
                              r'[a-z]{3,18}_[0-9]{8}(_[-a-zA-Z0-9_]{0,100}){0,1}',
                              r'[-a-zA-Z0-9_]+.(raw|RAW|wiff|wiff\.scan)'],
            'ncpu': None,
            'max_time_diff': 60 * 60 * 24 * 7 * 4,
            'sleep_duration': 600,
            'min_time_diff': 300,
            'output_file': None,
            'pattern': ".*",
            'loop': False,
            'exec': False}

        #: short name of this host, used to select the rules.
        self.hostname = socket.gethostbyaddr(socket.gethostname())[0].split('.')[0]
        #: rules of the current round.
        self.rules: List[Rule] = []
        #: worker processes running the converter commands; created by :meth:`run`.
        self.pool: multiprocessing.pool.Pool

        # MD5 of the command line -> command line, of all considered commands
        self.processed_commands: Dict[str, str] = {}

        # statistics for print_status; the per-round ones are reset by run
        self.round_number = 0
        self.round_start = 0.0
        self.matched_files = 0
        self.rule_matches: Counter[str] = Counter()
        self.rule_new_commands: Counter[str] = Counter()
        self.last_finished = 0
        print("using syslog as log.")

    def set_parameter(self, key: str, value: Any) -> None:
        """
        Set a parameter, see :class:`Fcc` for the available parameters.

        :param key: parameter name; legacy names (e.g. ``myOutputFile``) are translated.
        :param value: new value.
        """
        self.parameters[self.LEGACY_PARAMETER_NAMES.get(key, key)] = value

    # kept for backward compatibility with fcc_run_*.py
    set_para = set_parameter

    def read_config(self, url: str = '') -> Optional[List[Rule]]:
        """
        Fetch and parse the XML configuration.

        Called in each round, so changes of the configuration are applied
        without a restart.

        :param url: URL of the XML configuration.
        :return: the rules, or None if they could not be parsed.
        :raises SystemExit: if the URL cannot be read or the XML is malformed.
        """
        try:
            logger.info("trying to open '{0}' ... ".format(url))
            config_xml = urlopen(url).read()
            config_doc = xml.dom.minidom.parseString(config_xml)
            logger.info("read {0} ... ".format(url))
        except:
            logger.error("The XML config file is missing or malformed. Error: ")
            logger.error(sys.exc_info()[1])
            print("Unexpected error:", sys.exc_info()[1])
            sys.exit(1)

        # TODO(cp): use lxml
        try:
            return parse_config(config_doc)
        except:
            logger.error("could not parse xml configuration")
            return None

    def process(self, file_path: str) -> None:
        """
        Match a file against the rules and handle its converter commands.

        For each matching rule whose converted file does not exist yet, the
        command line is built; each command line is handled only once (by its
        MD5). In ``exec`` mode, the output directory is created and the command
        is submitted to the worker pool; otherwise it is only recorded in
        :attr:`processed_commands`, which :meth:`run` writes to the batch file.

        :param file_path: path of an instrument file.
        :raises SystemExit: if the output directory cannot be created.
        """
        file_path = os.path.normpath(file_path)
        file_dir = os.path.dirname(file_path)
        file_details = get_file_details(file_path)

        matching_rules = match_file_to_rules(file_details, self.rules, hostname=self.hostname)

        if matching_rules:
            self.matched_files += 1
            logger.debug(
                "found {0} rules matching rule(s) for file '{1}'.".format(len(matching_rules), file_path))

        for rule in matching_rules:
            rule_label = describe_rule(rule)
            self.rule_matches[rule_label] += 1
            output_dir = os.path.normpath("{0}/{1}".format(file_dir, rule["converterDir"]))

            # create the directory in the python way
            if not os.path.exists(output_dir) and self.parameters['exec']:
                try:
                    os.mkdir(output_dir)
                except OSError:
                    logger.error("mkdir {0} failed.".format(output_dir))
                    sys.exit(1)

            output_file = os.path.normpath(
                "{0}/{1}{2}".format(output_dir,
                                    os.path.splitext(os.path.basename(file_path))[0],
                                    rule["toFileExt"]))

            if os.path.exists(output_file):
                continue

            command = build_command(file_path, output_file, rule)
            command_md5 = hashlib.md5(command.encode("utf-8")).hexdigest()

            if command_md5 not in self.processed_commands:
                self.processed_commands[command_md5] = command
                self.rule_new_commands[rule_label] += 1
                if self.parameters['exec']:
                    self.pool.map_async(execute_command, [command],
                                        callback=lambda result: logger.info("callback {0}".format(result)))
                    logger.info("added|cmd='{}' to pool".format(command))

    def print_status(self, n_files: int, crawl_time: float) -> None:
        """
        Print the configuration, the applied rules and the job numbers of the
        current round; called by :meth:`run` in ``loop`` mode.

        A finished job is one whose command has ended, successfully or not.

        :param n_files: number of files found by the crawler.
        :param crawl_time: duration of the crawling in seconds.
        """
        parameters = self.parameters
        time_format = "%Y-%m-%d %H:%M:%S"
        now = time.time()
        new = sum(self.rule_new_commands.values())
        total = len(self.processed_commands)

        lines = ["=== fcc status | round {0} | {1} | host {2} ===".format(
                     self.round_number, time.strftime(time_format, time.localtime(now)), self.hostname),
                 "config : min_time_diff={0}s ({1:.4g} min)  max_time_diff={2}s ({3:.4g} days)".format(
                     parameters['min_time_diff'], parameters['min_time_diff'] / 60,
                     parameters['max_time_diff'], parameters['max_time_diff'] / 86400),
                 "         exec={0}  ncpu={1}  sleep_duration={2}s".format(
                     parameters['exec'], parameters['ncpu'], parameters['sleep_duration']),
                 "time   : round started {0}  next round {1}".format(
                     time.strftime(time_format, time.localtime(self.round_start)),
                     time.strftime(time_format, time.localtime(now + parameters['sleep_duration']))),
                 "round  : {0} files crawled in {1:.1f}s, {2} matched a rule".format(
                     n_files, crawl_time, self.matched_files),
                 "rules  : {0} of {1} rules applied".format(len(self.rule_matches), len(self.rules))]

        if self.rule_matches:
            lines.append("         matched     new  rule")
            for label, matches in self.rule_matches.most_common():
                lines.append("         {0:>7} {1:>7}  {2}".format(matches, self.rule_new_commands[label], label))

        if parameters['exec']:
            pending = len(self.pool._cache)  # type: ignore[attr-defined]
            finished = total - pending
            jobs = ["this round: {0} submitted, {1} finished".format(new, finished - self.last_finished),
                    "total: {0} submitted, {1} finished, {2} pending (running or queued)".format(
                        total, finished, pending)]
            self.last_finished = finished
        else:
            jobs = ["this round: {0} new commands (not executed)".format(new),
                    "total: {0} commands in '{1}'".format(total, parameters['output_file'])]
        lines.append("jobs   : " + jobs[0])
        lines.append("         " + jobs[1])

        print("\n".join(lines), flush=True)
        logger.info("status|round={0}|{1}|{2}".format(self.round_number, *jobs))

    def run(self) -> bool:
        """
        Crawl, match and convert; repeat if the ``loop`` parameter is set.

        :return: True after one round if ``loop`` is not set; otherwise it
            does not return.
        :raises SystemExit: if the crawl root does not exist or the worker
            pool cannot be created.
        """
        crawler = FgczCrawler(patterns=self.parameters['crawl_pattern'],
                              max_time_diff=self.parameters['max_time_diff'],
                              min_time_diff=self.parameters['min_time_diff'])

        if not os.path.exists(os.path.normpath(self.parameters['crawl_pattern'][0])):
            logger.error("{0} does not exsist.".format(self.parameters['crawl_pattern'][0]))
            sys.exit(1)

        if self.parameters['output_file'] is None:
            self.parameters['output_file'] = time.strftime('__%Y%m%d-%H%M%S-runme.bat', time.gmtime())

        # This is the part where the compute pool is created to utilize the compute box.
        # Note that the executed jobs might run on more than one thread/cpu.
        try:
            if self.parameters['exec'] and self.parameters['ncpu'] is None:
                self.parameters['ncpu'] = multiprocessing.cpu_count() - 1

            self.pool = multiprocessing.Pool(processes=self.parameters['ncpu'])
            logger.info("created pool having {0} processes.".format(self.parameters['ncpu']))
        except:
            logger.error("could not create pool.")
            sys.exit(1)

        while True:
            self.round_number += 1
            self.round_start = time.time()
            self.matched_files = 0
            self.rule_matches.clear()
            self.rule_new_commands.clear()

            logger.info("number of pending jobs in queue is {}.".format(
                len(self.pool._cache.keys())))  # type: ignore[attr-defined]
            self.rules = self.read_config(self.parameters['config_url']) or []
            logger.debug("found {0} rules in {1}".format(len(self.rules), self.parameters['config_url']))

            logger.info("computing rule versus file matching ...")
            start_time = time.time()

            # TODO(cp): filter files by self.parameters['pattern']
            files = crawler.crawl()
            crawl_time = time.time() - start_time
            for file_path in files:
                self.process(file_path)

            #map(lambda x: self.process(x), ffff)
            for f in crawler.run:
                #print(f)
                self.process(f)

            logger.info("matching done|time={0:.2f} seconds.".format(time.time() - tStart))

            if not self.parameters['exec']:
                with open(self.parameters['output_file'], 'w') as output:
                    output.write("\n".join(self.processed_commands.values()))

                msg = "wrote {0} lines to file '{1}'.".format(len(self.processed_commands),
                                                               self.parameters['output_file'])
                print(msg)
                logger.info(msg)

            if not self.parameters['loop']:
                return True

            self.print_status(len(files), crawl_time)
            logger.info("sleeping||for {0} seconds ...".format(self.parameters['sleep_duration']))
            time.sleep(self.parameters['sleep_duration'])


if __name__ == "__main__":
    try:
        import yaml
        fcc = Fcc()
        print(yaml.dump(fcc.read_config(url='https://fgcz-data.uzh.ch/config/fcc_config.xml')))
    except:
        print("yaml does not seems to run. exit")
