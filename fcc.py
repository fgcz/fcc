#!/usr/bin/env python3

# $HeadURL: http://fgcz-svn.uzh.ch/repos/fgcz/stable/proteomics/fcc/fcc.py $
# $Id: fcc.py 7518 2015-05-27 15:20:12Z cpanse $
# $Date: 2015-05-27 17:20:12 +0200 (Wed, 27 May 2015) $
# $Author: cpanse $


# Copyright 2008-2015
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
NAME
    (f)gcz (c)onverter (c)ontrol

SYNOPSIS
    on Microsoft OS

    on UNIX

    arguments:
    --output writes a batch file to run later manually
    --exec automatically triggers the execution of the generated converter commands
    --loop the FCC automatically restarts after it has finished one crawling round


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

SEE ALSO
    doi:10.1186/1751-0473-8-3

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
from types import FrameType
from typing import Any, Dict, List, Optional, Tuple

# a converter rule or a file details record: attribute name -> value
Rule = Dict[str, str]

PID_FILE_NAME = "fcc.pid"


def create_logger(name: str = "fcc", address: Tuple[str, int] = ("130.60.193.21", 514)) -> logging.Logger:
    """
    create a logger object
    """
    syslog_handler = logging.handlers.SysLogHandler(address=address)
    formatter = logging.Formatter('%(name)s %(message)s')
    syslog_handler.setFormatter(formatter)

    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.addHandler(syslog_handler)

    return logger


logger = create_logger()


class FgczCrawler:
    """
    walks the file system level by level; each level has to match the
    corresponding regular expression of the pattern list.
    """

    DEFAULT_PATTERNS = [r'/srv/www/htdocs/Data2San',
                        r'p[0-9]{3,4}',
                        r'Proteomics|Metabolomics',
                        r'(FUSION|G2HD|GCT|ORBI|QEXACTIVE|QEXACTIVEHF|QTOF|QTRAP|T100|TOFTOF|TRIPLETOF|TSQ|VELOS)_[0-9]',
                        r'[a-z]{3,18}_[0-9]{8}(_[-a-zA-Z0-9_]+){0,1}',
                        r'[-a-zA-Z0-9_]+.(raw|RAW|wiff|wiff\.scan)$']

    def __init__(self, patterns: Optional[List[str]] = None, max_time_diff: Optional[int] = None,
                 min_time_diff: int = 300) -> None:
        self.patterns: List[str] = patterns if patterns is not None else self.DEFAULT_PATTERNS
        self.regexes = [re.compile(pattern) for pattern in self.patterns]

        self.min_time_diff = min_time_diff
        self.max_time_diff = max_time_diff if max_time_diff is not None else 60 * 60 * 24 * 7 * 5  # five weeks
        self.min_size = 100 * 1024  # 100K Bytes

    def _walk(self, path: str, depth: int) -> List[str]:
        found: List[str] = []

        try:
            entries = os.listdir(path)
        except OSError:
            print(path)
            return found

        for entry in filter(self.regexes[depth].match, entries):
            entry_path = os.path.normpath("{0}/{1}".format(path, entry))
            if os.path.isdir(entry_path) and depth < len(self.regexes) - 1:
                found.extend(self._walk(entry_path, depth + 1))
            elif os.path.exists(entry_path):
                found.append(entry_path)

        found = [f for f in found if os.path.isfile(f) or os.path.isdir(f)]
        try:
            now = time.time()
            found = [f for f in found
                     if self.min_time_diff < now - os.path.getctime(f) < self.max_time_diff]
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
        traverse file system.

        :return: list of files
        """
        start_time = time.time()
        logger.info("crawling for files ...")
        files = self._walk(os.path.normpath(self.patterns[0]), 1)
        logger.info("crawling done|time={0:.2f} seconds|#files={nf}.".format(time.time() - start_time, nf=len(files)))

        return files


def signal_handler(signum: int, frame: Optional[FrameType]) -> None:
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
    runs a converter command line in a shell; executed by the worker pool.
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
    logger.error(error)
    print(error)
    sys.exit(1)


def parse_config(config_doc: xml.dom.minidom.Document) -> List[Rule]:
    """
    parse the XML config data.

    note: the keys of the returned rules are the XML attribute names.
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


FILE_PATH_REGEX = re.compile(
    r".*(p[0-9]+)[\\/](Metabolomics|Proteomics)[\\/]([A-Z0-9]+_[0-9]+)[\\/]([a-z]+)_(20[0-9][0-9][01][0-9][0123][0-9])[-0-9a-zA-Z_\/\.\\]*(\.[a-zA-Z0-9]+)$")


def get_file_details(file_path: str) -> Rule:
    """
    The method assumes standard FGCZ naming convention, meaning the project, instrument, user, date
    information are included in the path.

    example:
    /p195/Proteomics/LTQ_1/ebrunner_20081028_description/meta_info_for_exp.RAW

    :return: an empty dict if the path does not follow the convention.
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
    returns rules that are matched to instrument RAW-files.
    NOTE: date cmp function assumes YYYYMMDD!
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
    return "{0} {1} {2} {3}".format(rule["converterCmd"], rule["converterOptions"], input_file, output_file)


def usage() -> None:
    pass


class Fcc:
    """
    the fgcz converter control: crawls the file system, matches the files
    against the configured rules, and runs (or writes out) the converter commands.
    """

    # old parameter names (still used by fcc_run_*.py) -> current names
    LEGACY_PARAMETER_NAMES = {'myOutputFile': 'output_file',
                              'myPattern': 'pattern',
                              'sleepDuration': 'sleep_duration',
                              'nCPU': 'ncpu'}

    def __init__(self) -> None:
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

        self.hostname = socket.gethostbyaddr(socket.gethostname())[0].split('.')[0]
        self.rules: List[Rule] = []
        self.pool: multiprocessing.pool.Pool

        # MD5 of the command line -> command line, of all considered commands
        self.processed_commands: Dict[str, str] = {}
        print("using syslog as log.")

    def set_parameter(self, key: str, value: Any) -> None:
        """ class parameter setting; accepts the legacy parameter names, too. """
        self.parameters[self.LEGACY_PARAMETER_NAMES.get(key, key)] = value

    # kept for backward compatibility with fcc_run_*.py
    set_para = set_parameter

    def read_config(self, url: str = '') -> Optional[List[Rule]]:
        """
        reads the xml config file in each iteration to
        manage updated rules of the fcc_config.xml file.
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
        computes a match and executes cmd (add to spool dir)
        """
        file_path = os.path.normpath(file_path)
        file_dir = os.path.dirname(file_path)
        file_details = get_file_details(file_path)

        matching_rules = match_file_to_rules(file_details, self.rules, hostname=self.hostname)

        if matching_rules:
            logger.debug(
                "found {0} rules matching rule(s) for file '{1}'.".format(len(matching_rules), file_path))

        for rule in matching_rules:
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
                if self.parameters['exec']:
                    self.pool.map_async(execute_command, [command],
                                        callback=lambda result: logger.info("callback {0}".format(result)))
                    logger.info("added|cmd='{}' to pool".format(command))

    def run(self) -> bool:
        """
        crawl, match, and execute; repeats if the 'loop' parameter is set.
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
            logger.info("number of pending jobs in queue is {}.".format(
                len(self.pool._cache.keys())))  # type: ignore[attr-defined]
            self.rules = self.read_config(self.parameters['config_url']) or []
            logger.debug("found {0} rules in {1}".format(len(self.rules), self.parameters['config_url']))

            logger.info("computing rule versus file matching ...")
            start_time = time.time()

            # TODO(cp): filter files by self.parameters['pattern']
            for file_path in crawler.crawl():
                self.process(file_path)

            logger.info("matching done|time={0:.2f} seconds.".format(time.time() - start_time))

            if not self.parameters['exec']:
                with open(self.parameters['output_file'], 'w') as output:
                    output.write("\n".join(self.processed_commands.values()))

                msg = "wrote {0} lines to file '{1}'.".format(len(self.processed_commands),
                                                               self.parameters['output_file'])
                print(msg)
                logger.info(msg)

            if not self.parameters['loop']:
                return True

            logger.info("sleeping||for {0} seconds ...".format(self.parameters['sleep_duration']))
            time.sleep(self.parameters['sleep_duration'])


if __name__ == "__main__":
    try:
        import yaml
        fcc = Fcc()
        print(yaml.dump(fcc.read_config(url='http://fgcz-data.uzh.ch/config/fcc_config.xml')))
    except:
        print("yaml does not seems to run. exit")
