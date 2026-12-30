#!/usr/bin/env python
"""Command-line interface for protfasta.

``pfasta`` is a small CLI tool for parsing, sanitizing, and
manipulating protein FASTA files.  It is installed as an entry-point
when the *protfasta* package is installed.
"""

from __future__ import annotations

import random
import statistics
import sys
from os import path
from typing import Callable, NoReturn, Optional, cast

import protfasta
import argparse
from argparse import RawTextHelpFormatter
from protfasta import __version__ as VERSION_MAJ
from protfasta.protfasta_exceptions import ProtfastaException
from protfasta.utilities import _printable


# Where the sanitized sequences go when no -o is given.
DEFAULT_OUTPUT_FILENAME = 'output.fasta'

# statistics.quantiles() needs at least two data points to interpolate between.
MIN_SEQUENCES_FOR_QUARTILES = 2

# Both length filters are exclusive (shortest < length < longest), so the
# bounds have to be at least this far apart for any whole-number length to
# fit between them.
MIN_GAP_BETWEEN_LENGTH_BOUNDS = 2

## ===================================================================================================
##                              Main Script - hold onto your hat!
## ===================================================================================================


def stdout(msg: str, silent: bool) -> None:
    """Print *msg* to stdout unless *silent* is ``True``.

    Parameters
    ----------
    msg : str
        Message to print.
    silent : bool
        If ``True``, suppress output.
    """
    if not silent:
        print(_printable(msg))
        

####################################################################################################
#
#
def exit_error(msg: str) -> NoReturn:
    """Print a fatal-error message and terminate the process with status 1.

    Parameters
    ----------
    msg : str
        Error description shown to the user.
    """
    print('[FATAL ERROR]: %s' % (_printable(msg)))
    sys.exit(1)

####################################################################################################
#
#
def validate(instring: str, option: list[str]) -> str:
    """Validate and normalise a CLI option against allowed values.

    Parameters
    ----------
    instring : str
        The value supplied by the user.
    option : list[str]
        Acceptable lower-case values.

    Returns
    -------
    str
        The lower-cased input if it is valid; otherwise the process
        exits via :func:`exit_error`.
    """
    if instring.lower() not in option:
        exit_error('Could not find [%s] in list of valid options [%s]' % (instring, str(option)))

    return instring.lower()

####################################################################################################
#
#
def validate_int(val: str, min_val: int, param_name: str) -> int:
    """Parse a string as an integer and enforce a minimum value.

    Parameters
    ----------
    val : str
        The raw string from the command line.
    min_val : int
        The minimum acceptable integer value (inclusive).
    param_name : str
        Name of the parameter (used in error messages).

    Returns
    -------
    int
        The validated integer.  If *val* is not an integer, or is below
        *min_val*, the process exits via :func:`exit_error`.
    """
    try:
        val_i = int(val)
    except (TypeError, ValueError):
        exit_error('%s must be a numerical value >= %i' % (param_name, min_val))

    if val_i < min_val:
        exit_error('%s must be a numerical value >= %i' % (param_name, min_val))

    return val_i

def print_statistical_summary(data: list[list[str]]) -> None:
    """Print basic length statistics for a set of sequences.

    Parameters
    ----------
    data : list[list[str]]
        Parsed FASTA data -- a list of ``[header, sequence]`` pairs.
    """
    length_list: list[int] = []
    for d in data:
        length_list.append(len(d[1]))

    if not length_list:
        print('[STATS]: Total number of sequences : 0 ')
        return

    length_list.sort()

    # Quartiles by linear interpolation between the two nearest lengths (the
    # 'inclusive' method, which treats the data as the whole population - it
    # is, here - and is what numpy.percentile does by default). Indexing the
    # sorted list at int(n * q) instead is biased upwards: it reports the
    # larger of two lengths as their median.
    q50 = statistics.median(length_list)
    if len(length_list) < MIN_SEQUENCES_FOR_QUARTILES:
        q25 = q75 = q50
    else:
        (q25, _, q75) = statistics.quantiles(length_list, n=4, method='inclusive')

    print('[STATS]: Total number of sequences : %i ' % (len(length_list)))
    print('[STATS]: 25th percentile length    : %.1f ' % (q25))
    print('[STATS]: Median length             : %.1f ' % (q50))
    print('[STATS]: 75th percentile length    : %.1f ' % (q75))
    print('[STATS]: Longest sequence          : %i ' % (length_list[-1]))
    print('[STATS]: Shortest sequence         : %i ' % (length_list[0]))

    

        
####################################################################################################
#
#
def main() -> None:
    """Entry-point for the ``pfasta`` command-line tool.

    Parses arguments, reads the input FASTA file via
    :func:`protfasta.read_fasta`, applies any requested filters
    (length, sub-sampling, duplicate/invalid handling), and writes
    the result with :func:`protfasta.write_fasta`.
    """

    dsc = ('pfasta is a simple command-line tool for parsing, sanitizing, and manipulating\n'
           'protein-based FASTA files. It is the command-line utility from the package protfasta')

    parser = argparse.ArgumentParser(description=dsc, formatter_class=RawTextHelpFormatter)

    # note nargs means EITHER 0 or 1 arguments are accepted
    parser.add_argument("filename", nargs='?', help='Input FASTA file')

    parser.add_argument("-o", help="Output fasta file (is created)")
    parser.add_argument("--non-unique-header", help="Allow multiple records to share the same header. By default a duplicate\nheader is an error", action='store_true')
    parser.add_argument("--duplicate-record", help="How to deal with duplicate records in the file.\nOptions are ['ignore', 'fail', 'remove'] (default = fail)") 
    parser.add_argument("--duplicate-sequence", help="How to deal with duplicate sequences in the file.\nOptions are ['ignore', 'fail', 'remove'] (default = ignore)") 
    parser.add_argument("--invalid-sequence", help="How to deal with invalid (non-standard) residues in the file. Available options\nare shown below and described (default = fail)\n\nignore : skip invalid residues \nfail   : throw exception on invalid sequences \nremove : remove sequences with invalid characters \nconvert-all : Convert B->N, U->C, X->G, Z->Q, '*'->'', ' '->'',\n             '-'->'' (and throw exception if remaining invalid characters exist)\nconvert-res : same as convert-all except the alignment gap character '-' is\n             preserved and treated as valid (i.e. the file is read as an alignment)\nconvert-all-ignore - same as convert-all except invalid characters left over are ignored.\nconvert-res-ignore - same as convert-res except invalid characters left over are ignored.   \nconvert-all-remove - same as convert-all except sequences with invalid characters are removed.\nconvert-res-remove - same as convert-res except sequences with invalid characters are removed.   ")
    parser.add_argument("--empty-sequence", help="How to deal with a header that has no sequence after it.\nOptions are ['fail', 'remove'] (default = fail)")
    parser.add_argument("--leading-content", help="How to deal with anything other than blank lines before the first header.\nOptions are ['fail', 'remove'] (default = fail)")
    parser.add_argument("--number-lines", help="Number of residues per line in the output FASTA file (default = 60)")
    parser.add_argument("--shortest-seq", help="Minimum length filter; sequences shorter than or equal to this length are discarded")
    parser.add_argument("--longest-seq", help="Maximum length filter; sequences longer than or equal to this length are discarded")
    parser.add_argument("--random-subsample", help="Randomly sub-sample this many sequences from the final set")
    parser.add_argument("--random-seed", help="Seed for --random-subsample, so the same sub-sample can be drawn again.\nBy default a different sub-sample is drawn on every run")
    parser.add_argument("--print-statistics", help="Print information on the sequences",action='store_true') 
    parser.add_argument("--no-outputfile", help="Prevents pfasta from writing an output file ",action='store_true') 
    parser.add_argument("--silent", help="Generate no output to STDOUT other than a [FATAL ERROR] message if something goes wrong", action='store_true') 
    parser.add_argument("--remove-comma-from-header", help="Flag that, if set, commas in FASTA headers will be replaced with ';' characters. Useful if you have code that parses FASTA headers as part of a CSV file", action='store_true') 
    parser.add_argument("--version", help="Flag that, if set, means we just print the version and exit.", action='store_true') 

    args = parser.parse_args()
    silent = args.silent

    if args.version:
        print(VERSION_MAJ)
        sys.exit(0)

    # this behavior phenocopies the default behavior if we did not allow --version to overide
    # (argparse prefixes the message with the program name and 'error:' itself)
    if not args.filename:
        parser.error("the following arguments are required: filename")

    
    if not silent:

        print('')
        print('........................')
        print(f'pfasta version {VERSION_MAJ}')  
        print('Please report bugs to:\nhttps://github.com/holehouse-lab/protfasta')
        print('........................')


    if not path.exists(args.filename):
        exit_error('File %s does not exist'%(args.filename))
        

    # sanitize and set outfile (compared against None, so that -o '' is
    # reported as an unwritable path rather than quietly becoming the default)
    if args.o is not None:
        outfile = args.o
    else:
        outfile = DEFAULT_OUTPUT_FILENAME

    # Writing the output truncates it, and what gets written is the filtered
    # set of sequences - so if the output is the input, the input's other
    # records are gone for good. The files themselves are compared, not their
    # names, so a symlink or a differently-capitalised name is caught too.
    if not args.no_outputfile and protfasta.io._same_file(outfile, args.filename):
        exit_error('Output file [%s] is the input file, and writing it would overwrite the input. Pass a different name with -o' % (outfile))


    # sanitize and set uniuqe header
    if args.non_unique_header:
        expect_unique_header = False
    else:
        expect_unique_header = True

    # sanitize duplicate re
    if args.duplicate_record is not None:
        duplicate_record = validate(args.duplicate_record, ['ignore','fail','remove'])
    else:
        duplicate_record = 'fail'

    if args.duplicate_sequence is not None:
        duplicate_sequence = validate(args.duplicate_sequence, ['ignore','fail','remove'])
    else:
        duplicate_sequence = 'ignore'

    # 'ignore' (keep the record with an empty sequence) is not offered here,
    # because pfasta's job is to write a FASTA file and a record with no
    # sequence cannot be written
    if args.empty_sequence is not None:
        empty_sequence = validate(args.empty_sequence, ['fail','remove'])
    else:
        empty_sequence = 'fail'

    if args.leading_content is not None:
        leading_content = validate(args.leading_content, ['fail','remove'])
    else:
        leading_content = 'fail'

    # The -all and -res variants both use protfasta's built-in conversion
    # table; they differ only in whether the file is read as an alignment.
    # convert-all: '-' is stripped along with the other convertible
    # characters. convert-res: '-' is preserved as a gap character and
    # treated as valid, which is what alignment=True does.
    alignment = False
    if args.invalid_sequence is not None:
        invalid_sequence = validate(args.invalid_sequence, ['ignore',
                                                            'fail',
                                                            'remove',
                                                            'convert-all',
                                                            'convert-res',
                                                            'convert-all-ignore',
                                                            'convert-res-ignore',
                                                            'convert-all-remove',
                                                            'convert-res-remove'])

        if invalid_sequence.startswith('convert-'):
            (_, scope, *suffix) = invalid_sequence.split('-')
            alignment = (scope == 'res')
            invalid_sequence = '-'.join(['convert'] + suffix)

    else:
        invalid_sequence = 'fail'

    # note we compare against None (rather than relying on truthiness) so that
    # an explicitly-passed value of 0 is rejected/honoured rather than silently
    # ignored
    if args.number_lines is not None:
        number_of_lines = validate_int(args.number_lines, 5, '--number-lines')
    else:
        number_of_lines = 60

    if args.shortest_seq is not None:
        shortest = validate_int(args.shortest_seq, 0, '--shortest-seq')
    else:
        shortest = None

    if args.longest_seq is not None:
        longest = validate_int(args.longest_seq, 0, '--longest-seq')
    else:
        longest = None

    # sanitize and set uniuqe header
    if args.print_statistics:
        print_stats = True
    else:
        print_stats = False

    if args.random_subsample is not None:
        random_subsample = validate_int(args.random_subsample, 0, '--random-subsample')
    else:
        random_subsample = None

    random_seed: Optional[int]
    if args.random_seed is not None:
        random_seed = validate_int(args.random_seed, 0, '--random-seed')
    else:
        random_seed = None

    # equal and adjacent bounds are rejected too: both are exclusive, so with
    # (say) --shortest-seq 3 --longest-seq 4 a sequence would have to be longer
    # than 3 and shorter than 4 to survive, and nothing ever could
    if longest is not None and shortest is not None:
        if longest - shortest < MIN_GAP_BETWEEN_LENGTH_BOUNDS:
            exit_error('--longest-seq must be larger than --shortest-seq by at least %i (both bounds are exclusive, so nothing could pass otherwise)' % (MIN_GAP_BETWEEN_LENGTH_BOUNDS))

    hp: Optional[Callable[[str], str]]
    if args.remove_comma_from_header:
        def hp(s: str) -> str:
            return s.replace(',',';')
    else:
        hp = None



    # read in
    stdout('', silent)
    stdout('[INFO]: Reading in the file %s'%(args.filename), silent)
    if silent:
        verb=False
    else:
        verb=True
    # return_list=True is passed below, so the return value is always a list of
    # [header, sequence] pairs -- cast so the length/subsample filters that
    # follow are type-checkable.
    try:
        data: list[list[str]] = cast(list, protfasta.read_fasta(args.filename,
                                    expect_unique_header=expect_unique_header,
                                    header_parser=hp,
                                    duplicate_sequence_action=duplicate_sequence,
                                    duplicate_record_action=duplicate_record,
                                    invalid_sequence_action=invalid_sequence,
                                    alignment=alignment,
                                    return_list=True,
                                    verbose=verb,
                                    empty_sequence_action=empty_sequence,
                                    leading_content_action=leading_content))
    except ProtfastaException as e:
        # a data problem in the input is a normal failure mode for a
        # command-line tool, so report it cleanly rather than with a traceback
        exit_error(str(e))



    # if length filters are requested. Both bounds are exclusive: a sequence
    # survives only if it is strictly shorter than --longest-seq and strictly
    # longer than --shortest-seq
    if longest is not None:
        stdout('[INFO]: Filtering out sequences of %i residues or longer' % (longest), silent)
        data = [i for i in data if len(i[1]) < longest]

    if shortest is not None:
        stdout('[INFO]: Filtering out sequences of %i residues or shorter' % (shortest), silent)
        data = [i for i in data if len(i[1]) > shortest]

    if random_subsample is not None:
        if len(data) < random_subsample:
            stdout('[INFO]: Cannot subsample as the requested number to subsample (%i) is more than\n        the total number of sequences (%i). Using all sequences'%(random_subsample, len(data)), silent)
        else:
            stdout('[INFO]: Subsampling %i sequences from the complete dataset (%i)'%(random_subsample, len(data)), silent)
        # a generator of our own (rather than the module-level one) so that
        # a seed makes the sub-sample reproducible; with no seed it is seeded
        # from the operating system, as before
        random_generator = random.Random(random_seed)
        data = random_generator.sample(data, min(random_subsample, len(data)))

    # nothing left (the filters removed everything, or a subsample of 0 was
    # requested): say so and stop rather than writing an empty file
    if len(data) < 1:
        stdout('[INFO]: 0 sequences remain after filtering', silent)
        sys.exit(0)

    if print_stats and not silent:
        print_statistical_summary(data)

    if args.no_outputfile:
        stdout('[INFO]: No outputfile requested ',silent)
    else:
        stdout('[INFO]: Writing new sequence file [%s]...'%(outfile),silent)
        try:
            protfasta.write_fasta(data, outfile, linelength=number_of_lines)
        except ProtfastaException as e:
            exit_error(str(e))

        
                   
            



if __name__ == "__main__":
    main()
