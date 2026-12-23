#!/usr/bin/env python3
"""
runs the fgcz converter control (fcc) on the linux data server.

only one instance can run at a time; this is ensured by a pid file in the
temp directory, which is removed when fcc exits.
"""
import argparse
import os
import sys
import tempfile
from typing import List, Optional

import fcc

CRAWL_PATTERN = [r'/srv/www/htdocs/Data2San/',
                 r'p[0-9]{4,6}',
                 r'(Proteomics|Metabolomics)',
                 r'(RAPIFLEXIMG|TIMSTOFULTRA|TIMSTOF|TIMSTOFFLEX|TIMSTOFFLEXIMG|ASCEND|ASTRAL|EXPLORIS|QEXACTIVEHF|FUSION|QEXACTIVEHFX|LUMOS|QDA|GCT|G2HD|G2SI)_[0-9]',
                 r'[a-z]{2,18}_[0-9]{8}(_[-a-zA-Z0-9_]{0,100}){0,1}',
                 r'[-a-zA-Z0-9_]+.(d|raw|RAW|wiff|wiff\.scan)']

MIN_TIME_DIFF = 3600  # one hour
MAX_TIME_DIFF = 3600 * 24 * 30 * 1  # secs * hours * days * months


def get_pid_file() -> str:
    return os.path.join(tempfile.gettempdir(), fcc.PID_FILE_NAME)


def create_pid_file(pid_file: str) -> bool:
    """
    atomically creates the pid file.

    :return: False if the pid file already exists or could not be created.
    """
    try:
        fd = os.open(pid_file, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        print("{0} already exists.  exit.".format(pid_file))
        return False
    except OSError as error:
        print("creating {0} failed: {1}".format(pid_file, error))
        return False

    with os.fdopen(fd, 'w') as f:
        f.write("fcc is running")
    return True


def remove_pid_file(pid_file: str) -> None:
    try:
        os.unlink(pid_file)
    except FileNotFoundError:
        pass  # already removed, e.g., by fcc.signal_handler
    except OSError as error:
        print("removing '{0}' failed: {1}".format(pid_file, error))


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="fgcz converter control (fcc)")
    parser.add_argument("--output", metavar="FILE",
                        help="batch file the converter commands are written to (if not --exec)")
    parser.add_argument("--exec", action="store_true",
                        help="execute the converter commands")
    parser.add_argument("--loop", action="store_true",
                        help="restart crawling after each round")
    parser.add_argument("--pattern",
                        help="file pattern (currently not used by fcc)")
    parser.add_argument("--hostname",
                        help="hostname (currently not used by fcc)")
    parser.add_argument("--ncpu", type=int,
                        help="number of worker processes")
    return parser.parse_args(argv)


def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(argv)

    pid_file = get_pid_file()
    if not create_pid_file(pid_file):
        return 1

    try:
        opts, args = getopt.getopt(sys.argv[1:], "hoepl", [
                                   "help", "output=", "exec", "pattern=", "loop", "hostname=", "ncpu="])
    except getopt.GetoptError as err:
        print (str(err))
        sys.exit(2)

    fcc = fcc.Fcc()

    for o, value in opts:
        if o == "--output":
            fcc.set_para('myOutputFile', value)
        elif o == "--exec":
            fcc.set_para('exec', True)
        elif o == "--loop":
            fcc.set_para('loop', True)
        elif o == "--pattern":
            fcc.set_para('myPattern', value)
        elif o == "--hostname":
            fcc.set_para('hostname', value)
        elif o == "--ncpu":
            fcc.set_para('ncpu',  int(value))
        elif o in ("--help"):
            usage()
            sys.exit(0)
        else:
            usage()
            sys.exit(1)

    crawl_pattern = ['/srv/www/htdocs/Data2San/',
        'p[0-9]{2,6}', '(Proteomics|Metabolomics)',
        '(RAPIFLEXIMG|TIMSTOFULTRA|TIMSTOF|TIMSTOFFLEX|TIMSTOFFLEXIMG|ASCEND|ASTRAL|EXPLORIS|QEXACTIVEHF|FUSION|QEXACTIVEHFX|LUMOS|QDA|GCT|G2HD|G2SI)_[0-9]',
        '[a-z]{2,18}_[0-9]{8}(_[-a-zA-Z0-9_]{0,100}){0,1}',
        '[-a-zA-Z0-9_]+.(d|raw|RAW|wiff|wiff\.scan)']

    fcc.set_para('crawl_pattern', crawl_pattern)
    fcc.set_para('min_time_diff', 3600 * 2)
    fcc.set_para('max_time_diff', 3600 * 24 * 20)

    fcc.run()
    unlink_pidfile()
