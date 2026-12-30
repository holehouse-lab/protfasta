"""
Systematic test suite for the protfasta package.

Organized into test classes by functional area:
- TestImport: Package import verification
- TestConfigs: Configuration constants
- TestCheckSequenceIsValid: Sequence validation utility
- TestConvertToValid: Sequence conversion utility
- TestBuildCustomDictionary: Dictionary building utility
- TestRemoveInvalidSequences: Invalid sequence removal
- TestFailOnInvalidSequences: Invalid sequence failure
- TestConvertInvalidSequences: Invalid sequence conversion
- TestDuplicateUtilities: Duplicate detection/removal utilities
- TestConvertListToDictionary: List to dict conversion
- TestCheckInputs: Input parameter validation
- TestInternalParseFasta: Low-level FASTA parsing
- TestReadFastaBasic: Basic read_fasta usage
- TestReadFastaExpectUniqueHeader: expect_unique_header parameter
- TestReadFastaHeaderParser: header_parser parameter
- TestReadFastaDuplicateRecords: duplicate_record_action parameter
- TestReadFastaDuplicateSequences: duplicate_sequence_action parameter
- TestReadFastaInvalidSequences: invalid_sequence_action parameter
- TestReadFastaAlignment: alignment parameter
- TestReadFastaReturnList: return_list parameter
- TestReadFastaOutputFile: output_filename parameter
- TestReadFastaCorrectionDictionary: correction_dictionary parameter
- TestWriteFasta: write_fasta function
- TestNonASCIISequences: Non-ASCII characters in sequence data
- TestPathLikeArguments: pathlib.Path accepted wherever a filename is
- TestFileOpenErrors: OS-level file errors surface as ProtfastaException
- TestEndToEndCombinations: Combined parameter interactions
- TestReadFastaStream: read_fasta_stream streaming parser
- TestDuplicateRecordsMultiSequenceHeader: duplicate records under a header
  that also carries other sequences
- TestEncoding: byte-order marks and non-UTF-8 bytes
- TestParserEdgeCases: line-level edge cases in the parsing engine
- TestConverter: the shared sequence converter
- TestBatchedValidation: batched validation/conversion finds every offender
- TestWriteFastaAtomicity: write_fasta never leaves a partial file
- TestStreamRobustness: file-handling edge cases when streaming
- TestEmptySequenceAction: headers with no sequence (empty_sequence_action)
- TestLeadingContentAction: content before the first header
  (leading_content_action)
- TestAsciiOnlyUpperCasing: non-ASCII characters are never case-mapped
  into valid residues
- TestSequencesEmptiedByConversion: conversion that leaves no sequence
- TestStreamOutputValidation: the streaming tee applies write_fasta's checks
- TestWriteFastaRoundTripGuards: write_fasta refuses what would not read
  back unchanged, and only ever raises ProtfastaException
- TestDictionaryOverwriteWarning: a dictionary return that loses records warns
- TestCorrectionDictionaryWithAlignment: gap-converting dictionaries are
  refused in alignment mode
- TestErrorMessageDetails: invisible invalid characters are made visible
- TestStreamKeywordChecks: silence_warnings and the verbose summary
- TestVerboseOutput: what verbose=True reports, and silence without it
- TestDuplicateRecordsVersusSequences: a shared sequence is not a shared record
- TestWriteFastaLineLengthBoundaries: clamping and wrapping at the edges
- TestRemainingEdgeCases: assorted behaviours no other test pinned down
- TestReadFastaStreamParity: read_fasta and read_fasta_stream agree
- TestInputOutputFailures: files that fail after they were opened
- TestAppendToUnreadableFile: appending to a write-only file
- TestPrintableMessages: undecodable filenames in error messages
- TestLineLengthNumberTypes: fractional linelength of any number type
- TestCorrectionDictionaryCase: correction_dictionary is not case-sensitive
"""

import protfasta
from protfasta.protfasta_exceptions import ProtfastaException
from protfasta import _configs
from protfasta import utilities as _utilities
from protfasta import io as _io
import pytest
import errno
import gzip
import io
import sys
import os
import warnings
from decimal import Decimal
from fractions import Fraction

from pathlib import Path

HERE = Path(__file__).parent
TEST_DATA_DIR = protfasta._get_data('test_data')

# Known reference data from testset_1.fasta
WASL_HEADER = 'sp|O00401|WASL_HUMAN Neural Wiskott-Aldrich syndrome protein OS=Homo sapiens OX=9606 GN=WASL PE=1 SV=2'
WASL_SEQ = (
    'MSSVQQQPPPPRRVTNVGSLLLTPQENESLFTFLGKKCVTMSSAVVQLYAADRNCMWSKK'
    'CSGVACLVKDNPQRSYFLRIFDIKDGKLLWEQELYNNFVYNSPRGYFHTFAGDTCQVALN'
    'FANEEEAKKFRKAVTDLLGRRQRKSEKRRDPPNGPNLPMATVDIKNPEITTNRFYGPQVN'
    'NISHTKEKKKGKAKKKRLTKADIGTPSNFQHIGHVGWDPNTGFDLNNLDPELKNLFDMCG'
    'ISEAQLKDRETSKVIYDFIEKTGGVEAVKNELRRQAPPPPPPSRGGPPPPPPPPHNSGPP'
    'PPPARGRGAPPPPPSRAPTAAPPPPPPSRPSVAVPPPPPNRMYPPPPPALPSSAPSGPPP'
    'PPPSVLGVGPVAPPPPPPPPPPPGPPPPPGLPSDGDHQVPTTAGNKAALLDQIREGAQLK'
    'KVEQNSRPVSCSGRDALLDQIRQGIQLKSVADGQESTPPTPAPTSGIVGALMEVMQKRSK'
    'AIHSSDEDEDEDDEEDFEDDDEWED'
)

# File paths
SIMPLE_FILE = os.path.join(TEST_DATA_DIR, 'testset_1.fasta')
DUPLICATE_RECORD_FILE = os.path.join(TEST_DATA_DIR, 'testset_duplicate.fasta')
DUPLICATE_SEQ_FILE = os.path.join(TEST_DATA_DIR, 'testset_duplicate_seqs.fasta')
BADCHAR_FILE = os.path.join(TEST_DATA_DIR, 'test_data_with_bad_chars.fa')
NONSTANDARD_FILE = os.path.join(TEST_DATA_DIR, 'test_data_with_nonstandard_chars.fa')
FIXABLE_INVALID_FILE = os.path.join(TEST_DATA_DIR, 'fixable_invalid.fasta')
UNFIXABLE_INVALID_FILE = os.path.join(TEST_DATA_DIR, 'unfixable_invalid.fasta')
ALIGNED_VALID_FILE = os.path.join(TEST_DATA_DIR, 'aligned_seq_all_valid.fasta')
ALIGNED_CONVERTABLE_FILE = os.path.join(TEST_DATA_DIR, 'aligned_seq_all_valid_convertable.fasta')
ALIGNED_UNCONVERTABLE_FILE = os.path.join(TEST_DATA_DIR, 'aligned_seq_all_valid_unconvertable.fasta')


# ---------------------------------------------------------------------------
# TestImport
# ---------------------------------------------------------------------------
class TestImport:
    """Verify that the package can be imported and exposes the expected API."""

    def test_module_imported(self):
        assert "protfasta" in sys.modules

    def test_read_fasta_callable(self):
        assert callable(protfasta.read_fasta)

    def test_write_fasta_callable(self):
        assert callable(protfasta.write_fasta)

    def test_version_exists(self):
        assert hasattr(protfasta, '__version__')
        assert isinstance(protfasta.__version__, str)

    def test_get_data_returns_valid_path(self):
        path = protfasta._get_data('test_data')
        assert os.path.isdir(path)

    def test_exception_class_importable(self):
        assert issubclass(ProtfastaException, Exception)


# ---------------------------------------------------------------------------
# TestConfigs
# ---------------------------------------------------------------------------
class TestConfigs:
    """Verify configuration constants are correctly defined."""

    def test_standard_aas_count(self):
        assert len(_configs.STANDARD_AAS) == 20

    def test_standard_aas_are_uppercase_single_chars(self):
        for aa in _configs.STANDARD_AAS:
            assert len(aa) == 1
            assert aa.isupper()

    def test_standard_aas_with_gap_includes_dash(self):
        assert '-' in _configs.STANDARD_AAS_WITH_GAP
        assert len(_configs.STANDARD_AAS_WITH_GAP) == 21

    def test_standard_conversion_keys(self):
        expected_keys = {'B', 'U', 'X', 'Z', '*', '-', ' '}
        assert set(_configs.STANDARD_CONVERSION.keys()) == expected_keys

    def test_standard_conversion_values(self):
        assert _configs.STANDARD_CONVERSION['B'] == 'N'
        assert _configs.STANDARD_CONVERSION['U'] == 'C'
        assert _configs.STANDARD_CONVERSION['X'] == 'G'
        assert _configs.STANDARD_CONVERSION['Z'] == 'Q'
        assert _configs.STANDARD_CONVERSION['*'] == ''
        assert _configs.STANDARD_CONVERSION['-'] == ''
        assert _configs.STANDARD_CONVERSION[' '] == ''

    def test_standard_conversion_with_gap_preserves_dash(self):
        # STANDARD_CONVERSION_WITH_GAP should NOT have '-' as a key
        assert '-' not in _configs.STANDARD_CONVERSION_WITH_GAP

    def test_standard_conversion_with_gap_keys(self):
        expected_keys = {'B', 'U', 'X', 'Z', ' ', '*'}
        assert set(_configs.STANDARD_CONVERSION_WITH_GAP.keys()) == expected_keys


# ---------------------------------------------------------------------------
# TestCheckSequenceIsValid
# ---------------------------------------------------------------------------
class TestCheckSequenceIsValid:
    """Tests for utilities.check_sequence_is_valid."""

    def test_all_standard_aas_valid(self):
        seq = ''.join(_configs.STANDARD_AAS)
        valid, info = _utilities.check_sequence_is_valid(seq)
        assert valid is True
        assert info == 0

    def test_single_valid_residue(self):
        for aa in _configs.STANDARD_AAS:
            valid, info = _utilities.check_sequence_is_valid(aa)
            assert valid is True

    def test_invalid_residue_detected(self):
        valid, info = _utilities.check_sequence_is_valid('ACDEFX')
        assert valid is False
        assert info == 'X'

    def test_nonstandard_B(self):
        valid, info = _utilities.check_sequence_is_valid('ACDB')
        assert valid is False
        assert info == 'B'

    def test_nonstandard_U(self):
        valid, info = _utilities.check_sequence_is_valid('ACDU')
        assert valid is False
        assert info == 'U'

    def test_asterisk_invalid(self):
        valid, info = _utilities.check_sequence_is_valid('ACD*')
        assert valid is False
        assert info == '*'

    def test_dash_invalid_without_alignment(self):
        valid, info = _utilities.check_sequence_is_valid('A--CD')
        assert valid is False
        assert info == '-'

    def test_dash_valid_with_alignment(self):
        valid, info = _utilities.check_sequence_is_valid('A--CD', alignment=True)
        assert valid is True
        assert info == 0

    def test_empty_sequence_is_valid(self):
        valid, info = _utilities.check_sequence_is_valid('')
        assert valid is True

    def test_completely_invalid_char(self):
        valid, info = _utilities.check_sequence_is_valid('ACD@')
        assert valid is False
        assert info == '@'

    def test_lowercase_invalid(self):
        # sequences should be uppercased before validation by the parser
        valid, info = _utilities.check_sequence_is_valid('acde')
        assert valid is False

    def test_first_invalid_char_reported_in_sequence_order(self):
        valid, info = _utilities.check_sequence_is_valid('ACD*E-F.G')
        assert valid is False
        assert info == '*'

    def test_non_ascii_char_invalid(self):
        # exercises the non-ASCII (str.translate) path
        valid, info = _utilities.check_sequence_is_valid('ACDÉF')
        assert valid is False
        assert info == 'É'

    def test_non_ascii_with_alignment(self):
        assert _utilities.check_sequence_is_valid('A--CDÉ', alignment=True) == (False, 'É')
        assert _utilities.check_sequence_is_valid('A--CD\u00e9'.upper(), alignment=True)[0] is False

    def test_lone_surrogate_invalid(self):
        # what an undecodable byte looks like after surrogateescape decoding
        valid, info = _utilities.check_sequence_is_valid('ACD\udce9')
        assert valid is False
        assert info == '\udce9'

    def test_all_valid_ascii_and_non_ascii_paths_agree(self):
        # the ASCII fast path and the str fallback must give the same answer
        for seq in ['ACDEFGHIKLMNPQRSTVWY', 'ACD-', 'ACDB', '', 'X']:
            expected = _utilities.check_sequence_is_valid(seq)
            # force the non-ASCII path by appending and stripping a marker
            valid, info = _utilities.check_sequence_is_valid(seq + 'É')
            assert valid is False
            if expected[0]:
                assert info == 'É'
            else:
                assert info == expected[1]


# ---------------------------------------------------------------------------
# TestConvertToValid
# ---------------------------------------------------------------------------
class TestConvertToValid:
    """Tests for utilities.convert_to_valid."""

    def test_no_change_for_valid_sequence(self):
        seq = 'ACDEFGHIKLMNPQRSTVWY'
        assert _utilities.convert_to_valid(seq) == seq

    def test_B_converted_to_N(self):
        assert _utilities.convert_to_valid('ACDB') == 'ACDN'

    def test_U_converted_to_C(self):
        assert _utilities.convert_to_valid('ACDU') == 'ACDC'

    def test_X_converted_to_G(self):
        assert _utilities.convert_to_valid('ACDX') == 'ACDG'

    def test_Z_converted_to_Q(self):
        assert _utilities.convert_to_valid('ACDZ') == 'ACDQ'

    def test_asterisk_removed(self):
        assert _utilities.convert_to_valid('ACD*') == 'ACD'

    def test_dash_removed_without_alignment(self):
        assert _utilities.convert_to_valid('A--CD') == 'ACD'

    def test_dash_preserved_with_alignment(self):
        assert _utilities.convert_to_valid('A--CD', alignment=True) == 'A--CD'

    def test_space_removed(self):
        assert _utilities.convert_to_valid('A C D') == 'ACD'

    def test_multiple_conversions(self):
        assert _utilities.convert_to_valid('BUXZ') == 'NCGQ'

    def test_custom_dictionary(self):
        cd = {'.': 'A', '-': 'C'}
        assert _utilities.convert_to_valid('G.H-I', correction_dictionary=cd) == 'GAHCI'

    def test_custom_dictionary_overrides_defaults(self):
        # Custom dictionary should completely replace defaults
        cd = {'X': 'A'}
        result = _utilities.convert_to_valid('AXB', correction_dictionary=cd)
        # Only X is converted because custom dict replaces the default
        assert result == 'AAB'

    def test_multi_character_key(self):
        cd = {'XX': 'G', 'B': 'N'}
        assert _utilities.convert_to_valid('AXXB', correction_dictionary=cd) == 'AGN'

    def test_multi_character_keys_applied_in_a_single_pass(self):
        # 'AB' -> 'C' gives 'CC', and that output is not then picked up by
        # the 'CC' key: a replacement is never converted a second time
        cd = {'AB': 'C', 'CC': 'D'}
        assert _utilities.convert_to_valid('ABC', correction_dictionary=cd) == 'CC'

    def test_single_pass_whatever_the_key_lengths(self):
        # the same two single-character keys must behave the same way on
        # their own and alongside a multi-character key
        single = {'B': 'X', 'X': 'G'}
        mixed = {'B': 'X', 'X': 'G', 'QQ': 'Q'}
        assert _utilities.convert_to_valid('ACBXD', correction_dictionary=single) == 'ACXGD'
        assert _utilities.convert_to_valid('ACBXD', correction_dictionary=mixed) == 'ACXGD'

    def test_single_pass_is_independent_of_dictionary_order(self):
        forwards = {'AB': 'C', 'CC': 'D'}
        backwards = {'CC': 'D', 'AB': 'C'}
        assert (_utilities.convert_to_valid('ABCCAB', correction_dictionary=forwards)
                == _utilities.convert_to_valid('ABCCAB', correction_dictionary=backwards)
                == 'CDC')

    def test_longer_key_wins_where_two_match(self):
        cd = {'X': 'G', 'XX': 'A'}
        assert _utilities.convert_to_valid('XXX', correction_dictionary=cd) == 'AG'

    def test_keys_with_regex_metacharacters_are_literal(self):
        cd = {'*.': 'A', '[X]': 'G'}
        assert _utilities.convert_to_valid('C*.D[X]E', correction_dictionary=cd) == 'CADGE'

    def test_empty_key_raises(self):
        # an empty key would make str.replace insert between every residue
        with pytest.raises(ProtfastaException, match="keys of 'correction_dictionary'"):
            _utilities.convert_to_valid('ACD', correction_dictionary={'': 'X'})

    def test_non_string_value_raises(self):
        with pytest.raises(ProtfastaException, match="values of 'correction_dictionary'"):
            _utilities.convert_to_valid('ACD', correction_dictionary={'D': 5})

    def test_non_string_key_raises(self):
        with pytest.raises(ProtfastaException, match="keys of 'correction_dictionary'"):
            _utilities.convert_to_valid('ACD', correction_dictionary={5: 'D'})

    def test_clean_sequence_returned_unchanged(self):
        seq = 'ACDEFGHIKLMNPQRSTVWY'
        assert _utilities.convert_to_valid(seq) is seq
        assert _utilities.convert_to_valid(seq, alignment=True) is seq
        assert _utilities.convert_to_valid(seq, correction_dictionary={'.': 'A'}) is seq

    def test_non_ascii_untouched_by_builtin_table(self):
        assert _utilities.convert_to_valid('ACDÉ') == 'ACDÉ'


# ---------------------------------------------------------------------------
# TestBuildCustomDictionary
# ---------------------------------------------------------------------------
class TestBuildCustomDictionary:
    """Tests for utilities.build_custom_dictionary."""

    def test_empty_additional_dict(self):
        result = _utilities.build_custom_dictionary({})
        assert result == _configs.STANDARD_CONVERSION

    def test_additional_entries_merged(self):
        result = _utilities.build_custom_dictionary({'.': 'A'})
        assert result['.'] == 'A'
        # standard entries still present
        assert result['B'] == 'N'

    def test_override_standard_entry(self):
        result = _utilities.build_custom_dictionary({'B': 'G'})
        assert result['B'] == 'G'  # overridden, not 'N'

    def test_all_standard_keys_retained(self):
        result = _utilities.build_custom_dictionary({'Q': 'Z'})
        for key in _configs.STANDARD_CONVERSION:
            assert key in result


# ---------------------------------------------------------------------------
# TestRemoveInvalidSequences
# ---------------------------------------------------------------------------
class TestRemoveInvalidSequences:
    """Tests for utilities.remove_invalid_sequences."""

    def test_all_valid_kept(self):
        data = [['h1', 'ACDEF'], ['h2', 'GHIKL']]
        result = _utilities.remove_invalid_sequences(data)
        assert len(result) == 2

    def test_invalid_removed(self):
        data = [['h1', 'ACDEF'], ['h2', 'GHXKL']]
        result = _utilities.remove_invalid_sequences(data)
        assert len(result) == 1
        assert result[0][0] == 'h1'

    def test_all_invalid_gives_empty(self):
        data = [['h1', 'XBUZ'], ['h2', 'X*-']]
        result = _utilities.remove_invalid_sequences(data)
        assert len(result) == 0

    def test_alignment_mode_keeps_dashes(self):
        data = [['h1', 'A--CD'], ['h2', 'GHXKL']]
        result = _utilities.remove_invalid_sequences(data, alignment=True)
        assert len(result) == 1
        assert result[0][0] == 'h1'


# ---------------------------------------------------------------------------
# TestFailOnInvalidSequences
# ---------------------------------------------------------------------------
class TestFailOnInvalidSequences:
    """Tests for utilities.fail_on_invalid_sequences."""

    def test_valid_sequences_no_error(self):
        data = [['h1', 'ACDEF'], ['h2', 'GHIKL']]
        _utilities.fail_on_invalid_sequences(data)  # should not raise

    def test_invalid_sequence_raises(self):
        data = [['h1', 'ACXEF']]
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            _utilities.fail_on_invalid_sequences(data)

    def test_dash_raises_without_alignment(self):
        data = [['h1', 'A--CD']]
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            _utilities.fail_on_invalid_sequences(data)

    def test_dash_ok_with_alignment(self):
        data = [['h1', 'A--CD']]
        _utilities.fail_on_invalid_sequences(data, alignment=True)


# ---------------------------------------------------------------------------
# TestConvertInvalidSequences
# ---------------------------------------------------------------------------
class TestConvertInvalidSequences:
    """Tests for utilities.convert_invalid_sequences."""

    def test_converts_nonstandard(self):
        data = [['h1', 'ACBX']]
        result, count = _utilities.convert_invalid_sequences(data)
        assert result[0][1] == 'ACNG'
        assert count == 1

    def test_no_conversion_needed(self):
        data = [['h1', 'ACDEF']]
        result, count = _utilities.convert_invalid_sequences(data)
        assert result[0][1] == 'ACDEF'
        assert count == 0

    def test_count_reflects_modified_sequences(self):
        data = [['h1', 'ACBX'], ['h2', 'ACDEF'], ['h3', 'UZW']]
        result, count = _utilities.convert_invalid_sequences(data)
        assert count == 2

    def test_custom_dictionary(self):
        data = [['h1', 'AC.F']]
        result, count = _utilities.convert_invalid_sequences(data, correction_dictionary={'.': 'D'})
        assert result[0][1] == 'ACDF'
        assert count == 1


# ---------------------------------------------------------------------------
# TestDuplicateUtilities
# ---------------------------------------------------------------------------
class TestDuplicateUtilities:
    """Tests for duplicate detection/removal utilities."""

    def test_fail_on_duplicates_no_duplicates(self):
        data = [['h1', 'ACDEF'], ['h2', 'GHIKL']]
        _utilities.fail_on_duplicates(data)  # should not raise

    def test_fail_on_duplicates_with_duplicate(self):
        data = [['h1', 'ACDEF'], ['h1', 'ACDEF']]
        with pytest.raises(ProtfastaException, match='duplicate entries'):
            _utilities.fail_on_duplicates(data)

    def test_fail_on_duplicates_same_header_different_seq(self):
        # Same header but different sequence - not a duplicate record
        data = [['h1', 'ACDEF'], ['h1', 'GHIKL']]
        _utilities.fail_on_duplicates(data)  # should not raise

    def test_fail_on_duplicates_after_header_reused_with_other_sequence(self):
        # Regression: the old lookup only remembered the FIRST sequence seen
        # for a header, so once 'h1' appeared with a second sequence, a
        # repeat of that second sequence slipped through undetected.
        data = [['h1', 'ACDEF'], ['h1', 'GHIKL'], ['h1', 'GHIKL']]
        with pytest.raises(ProtfastaException, match='duplicate entries'):
            _utilities.fail_on_duplicates(data)

    def test_remove_duplicates_after_header_reused_with_other_sequence(self):
        data = [['h1', 'ACDEF'], ['h1', 'GHIKL'], ['h1', 'GHIKL'], ['h1', 'ACDEF']]
        result = _utilities.remove_duplicates(data)
        assert result == [['h1', 'ACDEF'], ['h1', 'GHIKL']]

    def test_record_hash_distinguishes_header_sequence_boundary(self):
        # The header/sequence split must be part of the key
        assert _utilities._record_hash('AB', 'CD') != _utilities._record_hash('A', 'BCD')
        assert _utilities._record_hash('h', 'ACD') == _utilities._record_hash('h', 'ACD')

    def test_record_hash_unambiguous_when_header_contains_nul(self):
        # Regression: the header and sequence used to be joined with a NUL
        # separator, so ('A\0', 'B') and ('A', '\0B') hashed identically
        assert _utilities._record_hash('A\x00', 'B') != _utilities._record_hash('A', '\x00B')

    def test_nul_records_are_not_duplicates(self, tmp_path):
        f = tmp_path / 'nul.fasta'
        f.write_bytes(b'>A\x00\nB\n>A\n\x00B\n')
        kwargs = dict(expect_unique_header=False, duplicate_record_action='remove',
                      invalid_sequence_action='ignore', return_list=True)
        assert len(protfasta.read_fasta(str(f), **kwargs)) == 2
        assert len(list(protfasta.read_fasta_stream(str(f), silence_warnings=True, **kwargs))) == 2

    def test_duplicates_compared_by_value_not_identity(self):
        # equal strings held in distinct objects are still duplicates
        a, b = 'ACDE', ''.join(['AC', 'DE'])
        assert a == b and a is not b
        assert len(_utilities.remove_duplicates([['h', a], ['h', b]])) == 1
        assert len(_utilities.remove_duplicate_sequences([['h1', a], ['h2', b]])) == 1
        with pytest.raises(ProtfastaException, match='duplicate entries'):
            _utilities.fail_on_duplicates([['h', a], ['h', b]])
        with pytest.raises(ProtfastaException, match='duplicate sequences'):
            _utilities.fail_on_duplicate_sequences([['h1', a], ['h2', b]])

    def test_remove_duplicates_header_with_many_sequences(self):
        # a header seen with three different sequences, each then repeated,
        # exercises the promotion from a single sequence to a set
        data = [['h', 'A'], ['h', 'C'], ['h', 'D'], ['h', 'C'], ['h', 'D'], ['h', 'A'], ['h', 'E']]
        assert _utilities.remove_duplicates(data) == [['h', 'A'], ['h', 'C'], ['h', 'D'], ['h', 'E']]
        with pytest.raises(ProtfastaException, match='record:\n>h\nC'):
            _utilities.fail_on_duplicates(data)

    def test_remove_functions_return_the_original_entries(self):
        data = [['h1', 'ACDE'], ['h1', 'ACDE'], ['h2', 'FGHI']]
        kept = _utilities.remove_duplicates(data)
        assert kept[0] is data[0] and kept[1] is data[2]
        kept = _utilities.remove_duplicate_sequences(data)
        assert kept[0] is data[0] and kept[1] is data[2]

    def test_fail_on_duplicate_sequences_with_empty_first_header(self):
        # an empty (falsy) header must still be reported as the first record
        with pytest.raises(ProtfastaException, match=r'1\. \n\n2\. h2'):
            _utilities.fail_on_duplicate_sequences([['', 'ACDE'], ['h2', 'ACDE']])

    def test_remove_duplicates(self):
        data = [['h1', 'ACDEF'], ['h1', 'ACDEF'], ['h2', 'GHIKL']]
        result = _utilities.remove_duplicates(data)
        assert len(result) == 2

    def test_remove_duplicates_keeps_first(self):
        data = [['h1', 'SEQ1'], ['h1', 'SEQ1'], ['h1', 'SEQ2']]
        result = _utilities.remove_duplicates(data)
        assert len(result) == 2
        assert result[0][1] == 'SEQ1'
        assert result[1][1] == 'SEQ2'

    def test_fail_on_duplicate_sequences_no_duplicates(self):
        data = [['h1', 'ACDEF'], ['h2', 'GHIKL']]
        _utilities.fail_on_duplicate_sequences(data)  # should not raise

    def test_fail_on_duplicate_sequences_with_duplicate(self):
        data = [['h1', 'ACDEF'], ['h2', 'ACDEF']]
        with pytest.raises(ProtfastaException, match='duplicate sequences'):
            _utilities.fail_on_duplicate_sequences(data)

    def test_remove_duplicate_sequences(self):
        data = [['h1', 'ACDEF'], ['h2', 'ACDEF'], ['h3', 'GHIKL']]
        result = _utilities.remove_duplicate_sequences(data)
        assert len(result) == 2
        assert result[0][0] == 'h1'
        assert result[1][0] == 'h3'

    def test_remove_duplicate_sequences_keeps_first(self):
        data = [['h1', 'SAME'], ['h2', 'SAME'], ['h3', 'SAME']]
        result = _utilities.remove_duplicate_sequences(data)
        assert len(result) == 1
        assert result[0][0] == 'h1'


# ---------------------------------------------------------------------------
# TestConvertListToDictionary
# ---------------------------------------------------------------------------
class TestConvertListToDictionary:
    """Tests for utilities.convert_list_to_dictionary."""

    def test_basic_conversion(self):
        raw = [['h1', 'ACDEF'], ['h2', 'GHIKL']]
        result = _utilities.convert_list_to_dictionary(raw)
        assert result == {'h1': 'ACDEF', 'h2': 'GHIKL'}

    def test_empty_list(self):
        result = _utilities.convert_list_to_dictionary([])
        assert result == {}

    def test_duplicate_headers_last_wins(self):
        raw = [['h1', 'SEQ1'], ['h1', 'SEQ2']]
        result = _utilities.convert_list_to_dictionary(raw)
        assert result['h1'] == 'SEQ2'

    def test_verbose_mode(self, capsys):
        raw = [['h1', 'ACDEF']]
        _utilities.convert_list_to_dictionary(raw, verbose=True)
        captured = capsys.readouterr()
        assert 'uniquely added' in captured.out

    def test_verbose_with_duplicates(self, capsys):
        raw = [['h1', 'SEQ1'], ['h1', 'SEQ2']]
        _utilities.convert_list_to_dictionary(raw, verbose=True)
        captured = capsys.readouterr()
        assert 'Overwriting' in captured.out


# ---------------------------------------------------------------------------
# TestCheckInputs
# ---------------------------------------------------------------------------
class TestCheckInputs:
    """Tests for io.check_inputs validation."""

    def _call_check_inputs(self, **kwargs):
        """Helper with valid defaults for all parameters."""
        defaults = dict(
            expect_unique_header=True,
            header_parser=None,
            check_header_parser=True,
            duplicate_record_action='fail',
            duplicate_sequence_action='ignore',
            invalid_sequence_action='fail',
            alignment=False,
            return_list=False,
            output_filename=None,
            verbose=False,
            correction_dictionary=None,
            empty_sequence_action='fail',
        )
        defaults.update(kwargs)
        _io.check_inputs(**defaults)

    def test_valid_defaults_pass(self):
        self._call_check_inputs()

    def test_expect_unique_header_non_bool_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'expect_unique_header'"):
            self._call_check_inputs(expect_unique_header='yes')
        with pytest.raises(ProtfastaException, match="keyword 'expect_unique_header'"):
            self._call_check_inputs(expect_unique_header=1)
        with pytest.raises(ProtfastaException, match="keyword 'expect_unique_header'"):
            self._call_check_inputs(expect_unique_header=None)

    def test_header_parser_non_callable_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'header_parser'"):
            self._call_check_inputs(header_parser='not_a_function')

    def test_header_parser_wrong_signature_fails(self):
        def bad_func():
            return "hello"
        with pytest.raises(ProtfastaException, match='testing the header_parser function'):
            self._call_check_inputs(header_parser=bad_func)

    def test_header_parser_returns_non_string_fails(self):
        def bad_func(s):
            return 42
        with pytest.raises(ProtfastaException, match='testing the header_parser function'):
            self._call_check_inputs(header_parser=bad_func)

    def test_header_parser_valid_passes(self):
        def good_func(s):
            return s.upper()
        self._call_check_inputs(header_parser=good_func)

    def test_header_parser_check_disabled(self):
        # A bad function should be accepted when check_header_parser=False
        def bad_func():
            return "hello"
        self._call_check_inputs(header_parser=bad_func, check_header_parser=False)

    def test_duplicate_record_action_invalid_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'duplicate_record_action'"):
            self._call_check_inputs(duplicate_record_action='invalid')
        with pytest.raises(ProtfastaException, match="keyword 'duplicate_record_action'"):
            self._call_check_inputs(duplicate_record_action='FAIL')

    def test_duplicate_record_action_valid_values(self):
        for val in ['ignore', 'fail', 'remove']:
            if val == 'ignore':
                self._call_check_inputs(duplicate_record_action=val, expect_unique_header=False)
            else:
                self._call_check_inputs(duplicate_record_action=val)

    def test_duplicate_sequence_action_invalid_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'duplicate_sequence_action'"):
            self._call_check_inputs(duplicate_sequence_action='invalid')

    def test_duplicate_sequence_action_valid_values(self):
        for val in ['ignore', 'fail', 'remove']:
            self._call_check_inputs(duplicate_sequence_action=val)

    def test_invalid_sequence_action_invalid_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'invalid_sequence_action'"):
            self._call_check_inputs(invalid_sequence_action='invalid')
        with pytest.raises(ProtfastaException, match="keyword 'invalid_sequence_action'"):
            self._call_check_inputs(invalid_sequence_action='Convert')

    def test_invalid_sequence_action_valid_values(self):
        for val in ['ignore', 'fail', 'remove', 'convert', 'convert-ignore', 'convert-remove']:
            self._call_check_inputs(invalid_sequence_action=val)

    def test_alignment_non_bool_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'alignment'"):
            self._call_check_inputs(alignment=1)
        with pytest.raises(ProtfastaException, match="keyword 'alignment'"):
            self._call_check_inputs(alignment='true')

    def test_return_list_non_bool_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'return_list'"):
            self._call_check_inputs(return_list=1)

    def test_verbose_non_bool_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'verbose'"):
            self._call_check_inputs(verbose='yes')

    def test_output_filename_non_string_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'output_filename'"):
            self._call_check_inputs(output_filename=123)

    def test_output_filename_string_passes(self):
        self._call_check_inputs(output_filename='output.fasta')

    def test_correction_dictionary_non_dict_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'correction_dictionary'"):
            self._call_check_inputs(correction_dictionary='not_a_dict')
        with pytest.raises(ProtfastaException, match="keyword 'correction_dictionary'"):
            self._call_check_inputs(correction_dictionary=[('B', 'N')])

    def test_correction_dictionary_valid_passes(self):
        self._call_check_inputs(correction_dictionary={'B': 'N'})

    def test_correction_dictionary_empty_key_fails(self):
        with pytest.raises(ProtfastaException, match="keys of 'correction_dictionary'"):
            self._call_check_inputs(correction_dictionary={'': 'N'})

    def test_correction_dictionary_non_string_value_fails(self):
        with pytest.raises(ProtfastaException, match="values of 'correction_dictionary'"):
            self._call_check_inputs(correction_dictionary={'B': None})

    def test_correction_dictionary_multi_char_key_passes(self):
        self._call_check_inputs(correction_dictionary={'XX': 'G'})

    def test_header_parser_non_callable_fails_even_when_check_disabled(self):
        # check_header_parser only controls the smoke test; a non-callable
        # can never work and used to surface as a TypeError mid-parse
        with pytest.raises(ProtfastaException, match="keyword 'header_parser'"):
            self._call_check_inputs(header_parser='not_a_function', check_header_parser=False)

    def test_check_header_parser_non_bool_fails(self):
        with pytest.raises(ProtfastaException, match="keyword 'check_header_parser'"):
            self._call_check_inputs(check_header_parser='yes')

    def test_ignore_with_expect_unique_incompatible(self):
        with pytest.raises(ProtfastaException, match='Cannot expect unique headers and ignore duplicate records'):
            self._call_check_inputs(
                duplicate_record_action='ignore',
                expect_unique_header=True,
            )

    def test_ignore_with_expect_unique_false_ok(self):
        self._call_check_inputs(
            duplicate_record_action='ignore',
            expect_unique_header=False,
        )


# ---------------------------------------------------------------------------
# TestInternalParseFasta
# ---------------------------------------------------------------------------
class TestInternalParseFasta:
    """Tests for io.internal_parse_fasta_file and _parse_fasta_all."""

    def test_parse_simple_file(self):
        result = _io.internal_parse_fasta_file(SIMPLE_FILE)
        assert len(result) == 9
        assert isinstance(result, list)
        assert isinstance(result[0], list)
        assert len(result[0]) == 2

    def test_parse_returns_correct_header_and_sequence(self):
        result = _io.internal_parse_fasta_file(SIMPLE_FILE)
        assert result[0][0] == WASL_HEADER
        assert result[0][1] == WASL_SEQ

    def test_sequences_uppercased(self):
        result = _io.internal_parse_fasta_file(SIMPLE_FILE)
        for entry in result:
            assert entry[1] == entry[1].upper()

    def test_file_not_found_raises(self):
        with pytest.raises(ProtfastaException, match='Unable to find file'):
            _io.internal_parse_fasta_file('/nonexistent/path/file.fasta')

    def test_duplicate_headers_with_expect_unique(self):
        with pytest.raises(ProtfastaException, match='duplicate header'):
            _io.internal_parse_fasta_file(DUPLICATE_RECORD_FILE, expect_unique_header=True)

    def test_duplicate_headers_without_expect_unique(self):
        result = _io.internal_parse_fasta_file(DUPLICATE_RECORD_FILE, expect_unique_header=False)
        assert len(result) == 3

    def test_header_parser_applied(self):
        def parser(h):
            return h.split('|')[1] if '|' in h else h
        result = _io.internal_parse_fasta_file(SIMPLE_FILE, header_parser=parser)
        assert result[0][0] == 'O00401'

    def test_parse_fasta_all_empty_content(self):
        result = _io._parse_fasta_all([])
        assert result == []

    def test_parse_fasta_all_blank_lines_skipped(self):
        content = ['>header1\n', 'ACDEF\n', '\n', '>header2\n', 'GHIKL\n']
        result = _io._parse_fasta_all(content)
        assert len(result) == 2
        assert result[0] == ['header1', 'ACDEF']
        assert result[1] == ['header2', 'GHIKL']

    def test_parse_fasta_all_multiline_sequence(self):
        content = ['>header\n', 'ACD\n', 'EFG\n', 'HIK\n']
        result = _io._parse_fasta_all(content)
        assert len(result) == 1
        assert result[0][1] == 'ACDEFGHIK'

    def test_parse_fasta_all_single_entry(self):
        content = ['>header\n', 'ACDEF\n']
        result = _io._parse_fasta_all(content)
        assert len(result) == 1
        assert result[0] == ['header', 'ACDEF']

    def test_verbose_output(self, capsys):
        _io.internal_parse_fasta_file(SIMPLE_FILE, verbose=True)
        captured = capsys.readouterr()
        assert 'Read in file' in captured.out
        assert 'Parsed file' in captured.out


# ---------------------------------------------------------------------------
# TestReadFastaBasic
# ---------------------------------------------------------------------------
class TestReadFastaBasic:
    """Basic read_fasta functionality tests."""

    def test_returns_dict_by_default(self):
        result = protfasta.read_fasta(SIMPLE_FILE)
        assert isinstance(result, dict)

    def test_reads_correct_count(self):
        result = protfasta.read_fasta(SIMPLE_FILE)
        assert len(result) == 9

    def test_reads_correct_sequence(self):
        result = protfasta.read_fasta(SIMPLE_FILE)
        assert result[WASL_HEADER] == WASL_SEQ

    def test_all_values_are_strings(self):
        result = protfasta.read_fasta(SIMPLE_FILE)
        for header, seq in result.items():
            assert isinstance(header, str)
            assert isinstance(seq, str)

    def test_all_sequences_nonempty(self):
        result = protfasta.read_fasta(SIMPLE_FILE)
        for seq in result.values():
            assert len(seq) > 0

        # ...and no residue was lost or invented along the way: the parsed
        # sequences hold exactly the non-header, non-whitespace characters
        # of the raw file, counted here without going through the parser
        with open(SIMPLE_FILE) as fh:
            n_residues_in_file = sum(len(line.strip()) for line in fh if not line.startswith('>'))
        assert sum(len(seq) for seq in result.values()) == n_residues_in_file

    def test_file_not_found(self):
        with pytest.raises(ProtfastaException, match='Unable to find file'):
            protfasta.read_fasta('/nonexistent/file.fasta')


# ---------------------------------------------------------------------------
# TestReadFastaExpectUniqueHeader
# ---------------------------------------------------------------------------
class TestReadFastaExpectUniqueHeader:
    """Tests for the expect_unique_header parameter."""

    def test_true_with_unique_headers(self):
        result = protfasta.read_fasta(SIMPLE_FILE, expect_unique_header=True)
        assert len(result) == 9

    def test_false_with_unique_headers(self):
        result = protfasta.read_fasta(SIMPLE_FILE, expect_unique_header=False)
        assert len(result) == 9

    def test_true_with_duplicate_headers_raises(self):
        with pytest.raises(ProtfastaException, match='duplicate header'):
            protfasta.read_fasta(DUPLICATE_RECORD_FILE, expect_unique_header=True)

    def test_non_bool_string_raises(self):
        with pytest.raises(ProtfastaException, match="keyword 'expect_unique_header'"):
            protfasta.read_fasta(SIMPLE_FILE, expect_unique_header='dog')

    def test_non_bool_int_raises(self):
        with pytest.raises(ProtfastaException, match="keyword 'expect_unique_header'"):
            protfasta.read_fasta(SIMPLE_FILE, expect_unique_header=1)

    def test_non_bool_none_raises(self):
        with pytest.raises(ProtfastaException, match="keyword 'expect_unique_header'"):
            protfasta.read_fasta(SIMPLE_FILE, expect_unique_header=None)


# ---------------------------------------------------------------------------
# TestReadFastaHeaderParser
# ---------------------------------------------------------------------------
class TestReadFastaHeaderParser:
    """Tests for the header_parser parameter."""

    def test_truncate_parser(self):
        def truncate(s):
            return s[0:10]
        result = protfasta.read_fasta(SIMPLE_FILE, header_parser=truncate)
        assert len(result) == 9
        assert WASL_HEADER[0:10] in result

    def test_parser_causing_all_same_header_collapses_dict(self):
        def constant(s):
            return "same"
        result = protfasta.read_fasta(
            SIMPLE_FILE,
            header_parser=constant,
            duplicate_sequence_action='ignore',
            expect_unique_header=False,
        )
        assert len(result) == 1  # dict overwrites

    def test_parser_causing_all_same_header_preserved_in_list(self):
        def constant(s):
            return "same"
        result = protfasta.read_fasta(
            SIMPLE_FILE,
            header_parser=constant,
            duplicate_sequence_action='ignore',
            expect_unique_header=False,
            return_list=True,
        )
        assert len(result) == 9

    def test_duplicate_parsed_headers_raise_with_expect_unique(self):
        def constant(s):
            return "same"
        with pytest.raises(ProtfastaException, match='duplicate header'):
            protfasta.read_fasta(SIMPLE_FILE, header_parser=constant)

    def test_no_arg_function_fails(self):
        def no_arg():
            return "hello"
        with pytest.raises(ProtfastaException, match='testing the header_parser function'):
            protfasta.read_fasta(SIMPLE_FILE, header_parser=no_arg)

    def test_function_that_fails_on_test_string(self):
        def bad_parser(s):
            return s.split('|')[1]
        with pytest.raises(ProtfastaException, match='testing the header_parser function'):
            protfasta.read_fasta(SIMPLE_FILE, header_parser=bad_parser, check_header_parser=True)

    def test_check_header_parser_disabled_allows_bad_parser(self):
        def bad_parser(s):
            return s.split('|')[1]
        # Should not raise during input checking
        result = protfasta.read_fasta(SIMPLE_FILE, header_parser=bad_parser, check_header_parser=False)
        assert len(result) == 9

    def test_parser_raising_mid_parse_is_a_protfasta_exception(self, tmp_path):
        # A parser that passes the smoke test but blows up on a real header
        # must still surface as a ProtfastaException, naming the header.
        f = tmp_path / 'in.fasta'
        f.write_text('>sp|P1|OK\nACDE\n>no_pipe_here\nFGHI\n')

        def strict(s):
            return s.split('|')[1]

        with pytest.raises(ProtfastaException, match='no_pipe_here'):
            protfasta.read_fasta(str(f), header_parser=strict, check_header_parser=False)
        with pytest.raises(ProtfastaException, match='no_pipe_here'):
            list(protfasta.read_fasta_stream(str(f), header_parser=strict, check_header_parser=False))

    def test_parser_returning_none_raises_rather_than_dropping_record(self, tmp_path):
        # Regression: a None header made the record look like header-less
        # sequence data, so it silently vanished from the result.
        f = tmp_path / 'in.fasta'
        f.write_text('>a\nACD\n>b\nEFG\n>c\nHIK\n')

        def sometimes_none(s):
            return None if s == 'b' else s

        with pytest.raises(ProtfastaException, match=r'returned NoneType.*\[b\]'):
            protfasta.read_fasta(str(f), header_parser=sometimes_none, check_header_parser=False)
        with pytest.raises(ProtfastaException, match=r'returned NoneType.*\[b\]'):
            list(protfasta.read_fasta_stream(str(f), header_parser=sometimes_none, check_header_parser=False))

    def test_parser_returning_non_string_raises(self, tmp_path):
        f = tmp_path / 'in.fasta'
        f.write_text('>a\nACD\n>b\nEFG\n')
        with pytest.raises(ProtfastaException, match=r'returned int.*\[b\]'):
            protfasta.read_fasta(str(f), header_parser=lambda s: 42 if s == 'b' else s, check_header_parser=False)

    def test_documented_accession_parser_passes_smoke_test(self):
        # the header parser shown in the documentation must survive the
        # default smoke test, which feeds it a string without a '|'
        def get_accession(header):
            return header.split('|')[1] if '|' in header else header

        result = protfasta.read_fasta(SIMPLE_FILE, header_parser=get_accession)
        assert 'O00401' in result

    def test_uniprot_id_parser(self):
        def uniprot_id(s):
            return s.split('|')[1] if '|' in s else s
        result = protfasta.read_fasta(SIMPLE_FILE, header_parser=uniprot_id)
        assert 'O00401' in result
        assert result['O00401'] == WASL_SEQ


# ---------------------------------------------------------------------------
# TestReadFastaDuplicateRecords
# ---------------------------------------------------------------------------
class TestReadFastaDuplicateRecords:
    """Tests for the duplicate_record_action parameter."""

    def test_fail_on_unique_data(self):
        result = protfasta.read_fasta(SIMPLE_FILE, duplicate_record_action='fail')
        assert len(result) == 9

    def test_fail_on_duplicate_data(self):
        with pytest.raises(ProtfastaException, match='duplicate header'):
            protfasta.read_fasta(DUPLICATE_RECORD_FILE, duplicate_record_action='fail')

    def test_ignore_requires_expect_unique_false(self):
        with pytest.raises(ProtfastaException, match='Cannot expect unique headers and ignore duplicate records'):
            protfasta.read_fasta(DUPLICATE_RECORD_FILE, duplicate_record_action='ignore')

    def test_ignore_with_expect_unique_false_as_list(self):
        result = protfasta.read_fasta(
            DUPLICATE_RECORD_FILE,
            duplicate_record_action='ignore',
            expect_unique_header=False,
            return_list=True,
        )
        assert len(result) == 3

    def test_ignore_with_expect_unique_false_as_dict(self):
        result = protfasta.read_fasta(
            DUPLICATE_RECORD_FILE,
            duplicate_record_action='ignore',
            expect_unique_header=False,
        )
        # Dict overwrites duplicate key -> 2 unique headers
        assert len(result) == 2

    def test_remove_with_expect_unique_true_raises(self):
        # Still raises because expect_unique_header=True triggers during parsing
        with pytest.raises(ProtfastaException, match='duplicate header'):
            protfasta.read_fasta(DUPLICATE_RECORD_FILE, duplicate_record_action='remove')

    def test_remove_with_expect_unique_false(self):
        result = protfasta.read_fasta(
            DUPLICATE_RECORD_FILE,
            duplicate_record_action='remove',
            expect_unique_header=False,
        )
        assert len(result) == 2

    def test_remove_as_list(self):
        result = protfasta.read_fasta(
            DUPLICATE_RECORD_FILE,
            duplicate_record_action='remove',
            expect_unique_header=False,
            return_list=True,
        )
        assert len(result) == 2

    def test_invalid_action_string_raises(self):
        with pytest.raises(ProtfastaException, match="keyword 'duplicate_record_action'"):
            protfasta.read_fasta(SIMPLE_FILE, duplicate_record_action='invalid')


# ---------------------------------------------------------------------------
# TestReadFastaDuplicateSequences
# ---------------------------------------------------------------------------
class TestReadFastaDuplicateSequences:
    """Tests for the duplicate_sequence_action parameter."""

    def test_fail_on_unique_data(self):
        result = protfasta.read_fasta(SIMPLE_FILE, duplicate_sequence_action='fail')
        assert len(result) == 9

    def test_fail_on_duplicate_sequences(self):
        with pytest.raises(ProtfastaException, match='duplicate sequences'):
            protfasta.read_fasta(DUPLICATE_SEQ_FILE, duplicate_sequence_action='fail')

    def test_ignore_keeps_all(self):
        result = protfasta.read_fasta(DUPLICATE_SEQ_FILE, duplicate_sequence_action='ignore')
        assert len(result) == 3

    def test_remove_keeps_first(self):
        result = protfasta.read_fasta(
            DUPLICATE_SEQ_FILE,
            duplicate_sequence_action='remove',
        )
        assert len(result) == 2

    def test_duplicate_seqs_not_duplicate_records(self):
        # Records are NOT duplicates (different headers), so duplicate_record_action='remove'
        # should not remove anything
        result = protfasta.read_fasta(DUPLICATE_SEQ_FILE, duplicate_record_action='remove')
        assert len(result) == 3

        # with unique headers enforced (the default, above) the record stage
        # is skipped altogether, so also run it for real
        result = protfasta.read_fasta(DUPLICATE_SEQ_FILE, duplicate_record_action='remove',
                                      expect_unique_header=False, return_list=True)
        assert len(result) == 3
        protfasta.read_fasta(DUPLICATE_SEQ_FILE, duplicate_record_action='fail', expect_unique_header=False)

    def test_invalid_action_string_raises(self):
        with pytest.raises(ProtfastaException, match="keyword 'duplicate_sequence_action'"):
            protfasta.read_fasta(SIMPLE_FILE, duplicate_sequence_action='invalid')


# ---------------------------------------------------------------------------
# TestReadFastaInvalidSequences
# ---------------------------------------------------------------------------
class TestReadFastaInvalidSequences:
    """Tests for the invalid_sequence_action parameter."""

    # --- fail ---
    def test_fail_default_on_bad_chars(self):
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(BADCHAR_FILE)

    def test_fail_explicit_on_bad_chars(self):
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(BADCHAR_FILE, invalid_sequence_action='fail')

    def test_fail_on_nonstandard_chars(self):
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(NONSTANDARD_FILE, invalid_sequence_action='fail')

    def test_fail_not_triggered_on_valid_data(self):
        result = protfasta.read_fasta(SIMPLE_FILE, invalid_sequence_action='fail')
        assert len(result) == 9

    # --- ignore ---
    def test_ignore_bad_chars(self):
        result = protfasta.read_fasta(BADCHAR_FILE, invalid_sequence_action='ignore')
        assert len(result) == 4

    def test_ignore_nonstandard_chars(self):
        result = protfasta.read_fasta(NONSTANDARD_FILE, invalid_sequence_action='ignore')
        assert len(result) == 4

    # --- remove ---
    def test_remove_all_bad_chars(self):
        result = protfasta.read_fasta(BADCHAR_FILE, invalid_sequence_action='remove')
        assert len(result) == 0

    def test_remove_all_nonstandard(self):
        result = protfasta.read_fasta(NONSTANDARD_FILE, invalid_sequence_action='remove')
        assert len(result) == 0

    # --- convert ---
    def test_convert_nonstandard_succeeds(self):
        result = protfasta.read_fasta(NONSTANDARD_FILE, invalid_sequence_action='convert')
        assert len(result) == 4

    def test_convert_bad_chars_fails(self):
        # Bad chars (like '.') aren't in the standard conversion table
        with pytest.raises(ProtfastaException, match='Despite fixing fixable errors'):
            protfasta.read_fasta(BADCHAR_FILE, invalid_sequence_action='convert')

    # --- convert-ignore ---
    def test_convert_ignore_nonstandard(self):
        result = protfasta.read_fasta(NONSTANDARD_FILE, invalid_sequence_action='convert-ignore')
        assert len(result) == 4

    def test_convert_ignore_bad_chars(self):
        result = protfasta.read_fasta(BADCHAR_FILE, invalid_sequence_action='convert-ignore')
        assert len(result) == 4

    # --- convert-remove ---
    def test_convert_remove_all_bad_chars(self):
        result = protfasta.read_fasta(BADCHAR_FILE, invalid_sequence_action='convert-remove')
        assert len(result) == 0

    def test_convert_remove_fixable(self):
        result = protfasta.read_fasta(FIXABLE_INVALID_FILE, invalid_sequence_action='convert-remove')
        assert len(result) == 1

    # --- invalid action string ---
    def test_invalid_action_string_raises(self):
        with pytest.raises(ProtfastaException, match="keyword 'invalid_sequence_action'"):
            protfasta.read_fasta(SIMPLE_FILE, invalid_sequence_action='invalid')


# ---------------------------------------------------------------------------
# TestReadFastaAlignment
# ---------------------------------------------------------------------------
class TestReadFastaAlignment:
    """Tests for the alignment parameter."""

    def test_alignment_preserves_dashes(self):
        result = protfasta.read_fasta(ALIGNED_VALID_FILE, alignment=True)
        assert result['Seq1'] == 'A-----CDEFGHIKLMNPQRSTVWY'
        assert result['Seq2'] == 'ACDEFGHIKL-----MNPQRSTVWY'
        assert result['Seq3'] == 'ACDEFGHIKLMNPQRSTVWY-----'

    def test_alignment_reads_all_three(self):
        result = protfasta.read_fasta(ALIGNED_VALID_FILE, alignment=True)
        assert len(result) == 3

    def test_without_alignment_dashes_fail(self):
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(ALIGNED_VALID_FILE)

    def test_non_bool_alignment_raises(self):
        with pytest.raises(ProtfastaException, match="keyword 'alignment'"):
            protfasta.read_fasta(ALIGNED_VALID_FILE, alignment=1)

    def test_aligned_convertable_fails_by_default(self):
        # Has convertable chars (*, B, Z) that should trigger fail
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(ALIGNED_CONVERTABLE_FILE, alignment=True)

    def test_aligned_convertable_with_convert(self):
        result = protfasta.read_fasta(
            ALIGNED_CONVERTABLE_FILE,
            alignment=True,
            invalid_sequence_action='convert',
        )
        assert result['Seq1'] == 'A-----CDEFGHIKLMNPQRSTVWY'
        assert len(result) == 3

    def test_aligned_unconvertable_fails_with_convert(self):
        with pytest.raises(ProtfastaException, match='Despite fixing fixable errors'):
            protfasta.read_fasta(
                ALIGNED_UNCONVERTABLE_FILE,
                alignment=True,
                invalid_sequence_action='convert',
            )

    def test_aligned_unconvertable_fails_by_default(self):
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(ALIGNED_UNCONVERTABLE_FILE, alignment=True)

    def test_aligned_unconvertable_convert_ignore(self):
        result = protfasta.read_fasta(
            ALIGNED_UNCONVERTABLE_FILE,
            alignment=True,
            invalid_sequence_action='convert-ignore',
        )
        assert result['Seq2'] == 'ACDEFGHIKL-----MNPQRSTVWYN'

    def test_aligned_unconvertable_remove_all(self):
        result = protfasta.read_fasta(
            ALIGNED_UNCONVERTABLE_FILE,
            alignment=True,
            invalid_sequence_action='remove',
        )
        assert len(result) == 0

    def test_aligned_valid_remove_keeps_all(self):
        result = protfasta.read_fasta(
            ALIGNED_VALID_FILE,
            alignment=True,
            invalid_sequence_action='remove',
        )
        assert len(result) == 3

    def test_without_alignment_remove_removes_dashed(self):
        # Without alignment flag, dashes are invalid -> all removed
        result = protfasta.read_fasta(
            ALIGNED_VALID_FILE,
            invalid_sequence_action='remove',
        )
        assert len(result) == 0


# ---------------------------------------------------------------------------
# TestReadFastaReturnList
# ---------------------------------------------------------------------------
class TestReadFastaReturnList:
    """Tests for the return_list parameter."""

    def test_returns_dict_by_default(self):
        result = protfasta.read_fasta(SIMPLE_FILE)
        assert isinstance(result, dict)

    def test_returns_list_when_true(self):
        result = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        assert isinstance(result, list)

    def test_list_elements_are_pairs(self):
        result = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        for entry in result:
            assert len(entry) == 2

    def test_list_preserves_order(self):
        result = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        assert result[0][0] == WASL_HEADER
        assert result[0][1] == WASL_SEQ

    def test_list_preserves_duplicate_records(self):
        result = protfasta.read_fasta(
            DUPLICATE_RECORD_FILE,
            duplicate_record_action='ignore',
            return_list=True,
            expect_unique_header=False,
        )
        assert len(result) == 3

    def test_list_count_matches_dict_count(self):
        as_dict = protfasta.read_fasta(SIMPLE_FILE)
        as_list = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        assert len(as_dict) == len(as_list)


# ---------------------------------------------------------------------------
# TestReadFastaOutputFile
# ---------------------------------------------------------------------------
class TestReadFastaOutputFile:
    """Tests for the output_filename parameter."""

    def test_output_file_written(self, tmp_path):
        outfile = str(tmp_path / 'output.fasta')
        result = protfasta.read_fasta(SIMPLE_FILE, output_filename=outfile)
        assert os.path.exists(outfile)
        # Read back and verify
        readback = protfasta.read_fasta(outfile)
        assert len(readback) == 9
        for k in result:
            assert readback[k] == result[k]

    def test_output_file_after_filtering(self, tmp_path):
        outfile = str(tmp_path / 'filtered.fasta')
        result = protfasta.read_fasta(
            DUPLICATE_SEQ_FILE,
            duplicate_sequence_action='remove',
            output_filename=outfile,
        )
        readback = protfasta.read_fasta(outfile)
        assert len(readback) == 2
        assert readback == result

    def test_empty_output_filename_raises(self):
        # '' used to be treated as "no output file" and silently skipped
        with pytest.raises(ProtfastaException, match='Unable to open file for writing'):
            protfasta.read_fasta(SIMPLE_FILE, output_filename='')


# ---------------------------------------------------------------------------
# TestReadFastaCorrectionDictionary
# ---------------------------------------------------------------------------
class TestReadFastaCorrectionDictionary:
    """Tests for the correction_dictionary parameter."""

    def test_correction_dict_without_convert_fails(self):
        # Passing a correction dictionary without requesting conversion should fail
        # because the file has invalid sequences and default action is 'fail'
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(NONSTANDARD_FILE, correction_dictionary={'.': 'A'})

    def test_custom_dict_overrides_default(self):
        # Standard dict maps X->G, but custom overrides all conversions
        with pytest.raises(ProtfastaException, match='Despite fixing fixable errors'):
            protfasta.read_fasta(
                NONSTANDARD_FILE,
                correction_dictionary={'.': 'A'},
                invalid_sequence_action='convert',
            )

    def test_custom_dict_for_bad_chars(self):
        cd = {'.': 'A', '-': 'C'}
        result = protfasta.read_fasta(
            BADCHAR_FILE,
            correction_dictionary=cd,
            invalid_sequence_action='convert',
        )
        assert len(result) == 4

    def test_incomplete_custom_dict_fails(self):
        # Only maps '.', but file also has '-'
        with pytest.raises(ProtfastaException, match='Despite fixing fixable errors'):
            protfasta.read_fasta(
                BADCHAR_FILE,
                correction_dictionary={'.': 'A'},
                invalid_sequence_action='convert',
            )

    def test_custom_dict_with_convert_ignore(self):
        cd = {'.': 'A'}
        result = protfasta.read_fasta(
            BADCHAR_FILE,
            correction_dictionary=cd,
            invalid_sequence_action='convert-ignore',
        )
        assert len(result) == 4


# ---------------------------------------------------------------------------
# TestWriteFasta
# ---------------------------------------------------------------------------
class TestWriteFasta:
    """Tests for write_fasta function."""

    def test_write_dict_roundtrip(self, tmp_path):
        original = protfasta.read_fasta(SIMPLE_FILE)
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta(original, outfile)
        readback = protfasta.read_fasta(outfile)
        for k in original:
            assert readback[k] == original[k]

    def test_write_list_roundtrip(self, tmp_path):
        original = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta(original, outfile)
        readback = protfasta.read_fasta(outfile, return_list=True)
        for idx in range(len(original)):
            assert readback[idx][0] == original[idx][0]
            assert readback[idx][1] == original[idx][1]

    def test_write_and_read_preserves_count(self, tmp_path):
        original = protfasta.read_fasta(SIMPLE_FILE)
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta(original, outfile)
        readback = protfasta.read_fasta(outfile)
        assert len(readback) == len(original)

    def test_append_mode(self, tmp_path):
        original = protfasta.read_fasta(SIMPLE_FILE)
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta(original, outfile)

        added = {'added_sequence': 'ASPAPSPAPSPAPSPAS'}
        protfasta.write_fasta(added, outfile, append_to_fasta=True)

        readback = protfasta.read_fasta(outfile)
        assert len(readback) == 10
        assert readback['added_sequence'] == 'ASPAPSPAPSPAPSPAS'
        for k in original:
            assert readback[k] == original[k]

    def test_append_to_file_without_trailing_line_break(self, tmp_path):
        # Regression: the new header used to be glued onto the last
        # sequence line, merging the appended record into the previous one
        outfile = tmp_path / 'noeol.fasta'
        outfile.write_bytes(b'>h1\nACDEF')
        protfasta.write_fasta({'h2': 'GHIKL'}, outfile, append_to_fasta=True)
        assert outfile.read_bytes() == b'>h1\nACDEF\n>h2\nGHIKL\n\n'
        assert protfasta.read_fasta(outfile) == {'h1': 'ACDEF', 'h2': 'GHIKL'}

    @pytest.mark.parametrize('ending', [b'\n', b'\r', b'\r\n', b'\n\n'])
    def test_append_to_terminated_file_adds_no_line_break(self, tmp_path, ending):
        outfile = tmp_path / 'eol.fasta'
        outfile.write_bytes(b'>h1\nACDEF' + ending)
        protfasta.write_fasta({'h2': 'GHIKL'}, outfile, append_to_fasta=True)
        assert outfile.read_bytes() == b'>h1\nACDEF' + ending + b'>h2\nGHIKL\n\n'

    def test_append_to_empty_file_adds_no_line_break(self, tmp_path):
        outfile = tmp_path / 'empty.fasta'
        outfile.write_bytes(b'')
        protfasta.write_fasta({'h1': 'ACDEF'}, outfile, append_to_fasta=True)
        assert outfile.read_bytes() == b'>h1\nACDEF\n\n'

    def test_ends_without_line_break_helper(self, tmp_path):
        f = tmp_path / 'f.fasta'
        assert _io._ends_without_line_break(f) is False  # missing
        assert _io._ends_without_line_break(tmp_path) is False  # a directory
        for content, expected in [(b'', False), (b'A', True), (b'A\n', False), (b'A\r', False), (b'A ', True)]:
            f.write_bytes(content)
            assert _io._ends_without_line_break(f) is expected, content

    def test_whitespace_only_sequence_raises(self, tmp_path):
        # Regression: a blank sequence was written, and then vanished when the
        # file was read back because the reader skips blank lines
        outfile = tmp_path / 'ws.fasta'
        for blank in (' ', '   ', '\t', ' \t '):
            with pytest.raises(ProtfastaException, match='is empty'):
                protfasta.write_fasta([['h1', 'ACD'], ['h2', blank]], outfile)
        assert not outfile.exists()

    def test_sequence_with_whitespace_and_residues_is_written(self, tmp_path):
        outfile = tmp_path / 'ws.fasta'
        protfasta.write_fasta([['h1', ' ACD']], outfile)
        assert outfile.read_text() == '>h1\n ACD\n\n'

    def test_append_to_nonexistent_creates(self, tmp_path):
        outfile = str(tmp_path / 'new.fasta')
        data = {'header1': 'ACDEF'}
        protfasta.write_fasta(data, outfile, append_to_fasta=True)
        readback = protfasta.read_fasta(outfile)
        assert readback['header1'] == 'ACDEF'

    def test_overwrite_mode(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta({'h1': 'ACDEF'}, outfile)
        protfasta.write_fasta({'h2': 'GHIKL'}, outfile)  # overwrites
        readback = protfasta.read_fasta(outfile)
        assert len(readback) == 1
        assert 'h2' in readback

    def test_linelength_default(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        seq = 'A' * 120
        protfasta.write_fasta({'header': seq}, outfile, linelength=60)
        with open(outfile) as f:
            lines = f.readlines()
        # Header line + 2 sequence lines (60+60) + possible trailing newline
        seq_lines = [line for line in lines if not line.startswith('>') and line.strip()]
        assert len(seq_lines) == 2
        assert len(seq_lines[0].strip()) == 60

    def test_linelength_none_no_wrap(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        seq = 'A' * 200
        protfasta.write_fasta({'header': seq}, outfile, linelength=None)
        with open(outfile) as f:
            lines = f.readlines()
        seq_lines = [line for line in lines if not line.startswith('>') and line.strip()]
        assert len(seq_lines) == 1
        assert len(seq_lines[0].strip()) == 200

    def test_linelength_false_no_wrap(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        seq = 'A' * 200
        protfasta.write_fasta({'header': seq}, outfile, linelength=False)
        with open(outfile) as f:
            lines = f.readlines()
        seq_lines = [line for line in lines if not line.startswith('>') and line.strip()]
        assert len(seq_lines) == 1

    def test_linelength_very_short_clamped_to_5(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        seq = 'A' * 20
        protfasta.write_fasta({'header': seq}, outfile, linelength=2)
        with open(outfile) as f:
            lines = f.readlines()
        seq_lines = [line for line in lines if not line.startswith('>') and line.strip()]
        # With linelength=5: 20/5 = 4 lines
        assert len(seq_lines) == 4
        assert seq_lines == ['AAAAA\n'] * 4

    def test_write_empty_sequence_raises(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        with pytest.raises(ProtfastaException, match='is empty'):
            protfasta.write_fasta({'header': ''}, outfile)

    def test_write_list_bad_element_raises(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        with pytest.raises(ProtfastaException, match='2-position sublist'):
            protfasta.write_fasta([['header_only']], outfile)

    def test_write_multiple_sequences(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        data = {'h1': 'ACDEF', 'h2': 'GHIKL', 'h3': 'MNPQR'}
        protfasta.write_fasta(data, outfile)
        readback = protfasta.read_fasta(outfile)
        assert len(readback) == 3
        for k in data:
            assert readback[k] == data[k]

    def test_unsupported_container_raises(self, tmp_path):
        # A tuple of pairs is not supported - this should be a clean
        # ProtfastaException rather than an UnboundLocalError.
        outfile = str(tmp_path / 'test.fasta')
        with pytest.raises(ProtfastaException, match="keyword 'fasta_data'"):
            protfasta.write_fasta((('h1', 'ACDEF'),), outfile)

    def test_generator_input_raises(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        with pytest.raises(ProtfastaException, match="keyword 'fasta_data'"):
            protfasta.write_fasta((x for x in [['h1', 'ACDEF']]), outfile)

    def test_numeric_string_linelength_accepted(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta({'header': 'A' * 120}, outfile, linelength='60')
        with open(outfile) as f:
            seq_lines = [line for line in f if not line.startswith('>') and line.strip()]
        assert len(seq_lines) == 2

    def test_non_numeric_linelength_raises(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        with pytest.raises(ProtfastaException, match="keyword 'linelength'"):
            protfasta.write_fasta({'header': 'ACDEF'}, outfile, linelength='sixty')

    def test_exact_output_format(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta({'h1': 'A' * 12, 'h2': 'CDE'}, outfile, linelength=5)
        with open(outfile) as f:
            assert f.read() == '>h1\nAAAAA\nAAAAA\nAA\n\n>h2\nCDE\n\n'

    def test_exact_output_format_single_line(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta([['h1', 'A' * 12]], outfile, linelength=None)
        with open(outfile) as f:
            assert f.read() == '>h1\nAAAAAAAAAAAA\n\n'

    def test_dict_and_list_input_write_identical_files(self, tmp_path):
        d = protfasta.read_fasta(SIMPLE_FILE)
        as_list = [[k, v] for k, v in d.items()]
        f1 = tmp_path / 'a.fasta'
        f2 = tmp_path / 'b.fasta'
        protfasta.write_fasta(d, f1)
        protfasta.write_fasta(as_list, f2)
        assert f1.read_bytes() == f2.read_bytes()

    def test_linelength_zero_no_wrap(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta({'header': 'A' * 200}, outfile, linelength=0)
        with open(outfile) as f:
            seq_lines = [line for line in f if not line.startswith('>') and line.strip()]
        assert len(seq_lines) == 1

    def test_linelength_negative_no_wrap(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta({'header': 'A' * 200}, outfile, linelength=-3)
        with open(outfile) as f:
            assert f.read() == '>header\n%s\n\n' % ('A' * 200)

    def test_tuple_pairs_accepted(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta([('h1', 'ACD'), ('h2', 'EFG')], outfile)
        assert protfasta.read_fasta(outfile) == {'h1': 'ACD', 'h2': 'EFG'}

    def test_non_string_sequence_raises(self, tmp_path):
        # a list of residues used to raise a raw TypeError when wrapped and
        # be str()-ed into the file when written on a single line
        outfile = tmp_path / 'out.fasta'
        for bad in (['A', 'C', 'D'], 12345, None, b'ACD'):
            with pytest.raises(ProtfastaException, match='not a string'):
                protfasta.write_fasta({'h': bad}, outfile)
            with pytest.raises(ProtfastaException, match='not a string'):
                protfasta.write_fasta({'h': bad}, outfile, linelength=None)
        assert not outfile.exists()

    def test_non_string_header_raises(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='not a string'):
            protfasta.write_fasta({7: 'ACD'}, outfile)
        assert not outfile.exists()

    def test_line_break_in_header_raises(self, tmp_path):
        # a break inside a header would be read back as a record boundary
        outfile = tmp_path / 'out.fasta'
        for header in ('a\nb', 'a\rb', 'trailing\n'):
            with pytest.raises(ProtfastaException, match='line break'):
                protfasta.write_fasta({header: 'ACD'}, outfile)
        assert not outfile.exists()

    def test_line_break_in_sequence_raises(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        for seq in ('AC\nD', 'AC\rD'):
            with pytest.raises(ProtfastaException, match='line break'):
                protfasta.write_fasta([['h', seq]], outfile)
        assert not outfile.exists()

    def test_flat_list_of_strings_raises(self, tmp_path):
        # ['h1', 'AC'] is not a list of pairs, even though each element
        # happens to have length two; it used to be written as two records
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='2-position sublist'):
            protfasta.write_fasta(['h1', 'AC'], outfile)
        assert not outfile.exists()

    def test_append_to_fasta_non_bool_raises(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='append_to_fasta'):
            protfasta.write_fasta({'h': 'ACD'}, outfile, append_to_fasta='yes')
        assert not outfile.exists()


# ---------------------------------------------------------------------------
# TestNonASCIISequences
# ---------------------------------------------------------------------------
class TestNonASCIISequences:
    """Non-ASCII characters in sequence data must not crash the parser.

    Duplicate detection hashes every sequence *before* invalid-residue
    handling gets a chance to flag or strip it, so the hashing step has to
    tolerate arbitrary characters.
    """

    @pytest.fixture
    def nonascii_file(self, tmp_path):
        f = tmp_path / 'nonascii.fasta'
        f.write_text('>h1\nACDEÉF\n>h2\nGHIKL\n', encoding='utf-8')
        return str(f)

    def test_seq_hash_handles_non_ascii(self):
        digest = _utilities._seq_hash('ACDEÉF')
        assert isinstance(digest, bytes)
        assert len(digest) == 16

    def test_seq_hash_distinguishes_non_ascii(self):
        assert _utilities._seq_hash('ACDÉ') != _utilities._seq_hash('ACDÊ')

    def test_ignore_keeps_non_ascii_record(self, nonascii_file):
        result = protfasta.read_fasta(nonascii_file, invalid_sequence_action='ignore')
        assert len(result) == 2
        assert result['h1'] == 'ACDEÉF'

    def test_fail_raises_protfasta_exception(self, nonascii_file):
        # Must be a ProtfastaException, not a UnicodeEncodeError
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(nonascii_file)

    def test_remove_drops_non_ascii_record(self, nonascii_file):
        result = protfasta.read_fasta(nonascii_file, invalid_sequence_action='remove')
        assert len(result) == 1
        assert 'h2' in result

    def test_duplicate_sequence_remove_with_non_ascii(self, nonascii_file):
        result = protfasta.read_fasta(
            nonascii_file,
            invalid_sequence_action='ignore',
            duplicate_sequence_action='remove',
        )
        assert len(result) == 2

    def test_streaming_handles_non_ascii(self, nonascii_file):
        streamed = list(protfasta.read_fasta_stream(
            nonascii_file,
            invalid_sequence_action='ignore',
            duplicate_sequence_action='remove',
            silence_warnings=True,
        ))
        assert len(streamed) == 2


# ---------------------------------------------------------------------------
# TestPathLikeArguments
# ---------------------------------------------------------------------------
class TestPathLikeArguments:
    """pathlib.Path objects are accepted anywhere a filename is expected."""

    def test_read_fasta_accepts_path(self):
        result = protfasta.read_fasta(Path(SIMPLE_FILE))
        assert len(result) == 9

    def test_read_fasta_output_filename_accepts_path(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        protfasta.read_fasta(SIMPLE_FILE, output_filename=outfile)
        assert outfile.exists()
        assert protfasta.read_fasta(outfile) == protfasta.read_fasta(SIMPLE_FILE)

    def test_write_fasta_accepts_path(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta({'h1': 'ACDEF'}, outfile)
        assert protfasta.read_fasta(outfile)['h1'] == 'ACDEF'

    def test_read_fasta_stream_accepts_path(self):
        streamed = list(protfasta.read_fasta_stream(Path(SIMPLE_FILE)))
        assert len(streamed) == 9

    def test_stream_output_filename_accepts_path(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        list(protfasta.read_fasta_stream(SIMPLE_FILE, output_filename=outfile))
        assert len(protfasta.read_fasta(outfile)) == 9

    def test_integer_filename_rejected(self):
        # open() would treat an int as a file descriptor and silently read
        # from it; we want a clear error instead.
        with pytest.raises(ProtfastaException, match="keyword 'filename'"):
            protfasta.read_fasta(0)

    def test_integer_filename_rejected_streaming(self):
        with pytest.raises(ProtfastaException, match="keyword 'filename'"):
            protfasta.read_fasta_stream(0)


# ---------------------------------------------------------------------------
# TestFileOpenErrors
# ---------------------------------------------------------------------------
class TestFileOpenErrors:
    """Every file-open failure mode surfaces as a ProtfastaException."""

    def test_directory_instead_of_file(self, tmp_path):
        with pytest.raises(ProtfastaException, match='Unable to read file'):
            protfasta.read_fasta(str(tmp_path))

    def test_directory_instead_of_file_streaming(self, tmp_path):
        with pytest.raises(ProtfastaException, match='Unable to read file'):
            list(protfasta.read_fasta_stream(str(tmp_path)))

    def test_missing_file_message(self):
        with pytest.raises(ProtfastaException, match='Unable to find file'):
            protfasta.read_fasta('/nonexistent/path/file.fasta')


# ---------------------------------------------------------------------------
# TestEndToEndCombinations
# ---------------------------------------------------------------------------
class TestEndToEndCombinations:
    """Tests for combinations of parameters and edge cases."""

    def test_verbose_flag(self, capsys):
        protfasta.read_fasta(
            DUPLICATE_SEQ_FILE,
            duplicate_sequence_action='remove',
            verbose=True,
        )
        captured = capsys.readouterr()
        assert 'Parsed file to recover 3 sequences' in captured.out
        assert 'Removed 1 of 3 due to duplicate sequences' in captured.out

    def test_convert_remove_then_read_back(self, tmp_path):
        outfile = str(tmp_path / 'output.fasta')
        result = protfasta.read_fasta(
            FIXABLE_INVALID_FILE,
            invalid_sequence_action='convert-remove',
            output_filename=outfile,
        )
        assert len(result) == 1
        # Read back - should be clean standard amino acids
        readback = protfasta.read_fasta(outfile)
        assert len(readback) == 1

    def test_alignment_write_roundtrip(self, tmp_path):
        outfile = str(tmp_path / 'aligned.fasta')
        result = protfasta.read_fasta(ALIGNED_VALID_FILE, alignment=True)
        protfasta.write_fasta(result, outfile)
        readback = protfasta.read_fasta(outfile, alignment=True)
        for k in result:
            assert readback[k] == result[k]

    def test_header_parser_with_duplicate_removal(self):
        def first_word(s):
            return s.split()[0]
        result = protfasta.read_fasta(
            SIMPLE_FILE,
            header_parser=first_word,
            duplicate_sequence_action='remove',
        )
        assert len(result) == 9

    def test_return_list_with_duplicate_removal(self):
        result = protfasta.read_fasta(
            DUPLICATE_SEQ_FILE,
            duplicate_sequence_action='remove',
            return_list=True,
        )
        assert isinstance(result, list)
        assert len(result) == 2

    def test_read_write_read_consistency(self, tmp_path):
        """Read -> write -> read should give identical data."""
        outfile = str(tmp_path / 'roundtrip.fasta')
        original = protfasta.read_fasta(SIMPLE_FILE)
        protfasta.write_fasta(original, outfile)
        readback = protfasta.read_fasta(outfile)
        assert original == readback

    def test_read_write_read_list_consistency(self, tmp_path):
        """Read (list) -> write -> read (list) should give identical data."""
        outfile = str(tmp_path / 'roundtrip.fasta')
        original = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        protfasta.write_fasta(original, outfile)
        readback = protfasta.read_fasta(outfile, return_list=True)
        assert len(original) == len(readback)
        for o, r in zip(original, readback):
            assert o[0] == r[0]
            assert o[1] == r[1]

    def test_large_linelength_roundtrip(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        original = protfasta.read_fasta(SIMPLE_FILE)
        protfasta.write_fasta(original, outfile, linelength=200)
        readback = protfasta.read_fasta(outfile)
        assert original == readback

    def test_multiple_appends(self, tmp_path):
        outfile = str(tmp_path / 'test.fasta')
        protfasta.write_fasta({'h1': 'ACDEF'}, outfile)
        protfasta.write_fasta({'h2': 'GHIKL'}, outfile, append_to_fasta=True)
        protfasta.write_fasta({'h3': 'MNPQR'}, outfile, append_to_fasta=True)
        readback = protfasta.read_fasta(outfile)
        assert len(readback) == 3
        assert readback['h1'] == 'ACDEF'
        assert readback['h2'] == 'GHIKL'
        assert readback['h3'] == 'MNPQR'


# ---------------------------------------------------------------------------
# TestReadFastaStream
# ---------------------------------------------------------------------------
class TestReadFastaStream:
    """Tests for read_fasta_stream, the streaming counterpart to read_fasta."""

    def test_is_callable(self):
        assert callable(protfasta.read_fasta_stream)

    def test_returns_generator(self):
        import types
        result = protfasta.read_fasta_stream(SIMPLE_FILE)
        assert isinstance(result, types.GeneratorType)

    def test_yields_tuples_by_default(self):
        for record in protfasta.read_fasta_stream(SIMPLE_FILE):
            assert isinstance(record, tuple)
            assert len(record) == 2
            break

    def test_yields_lists_with_return_list(self):
        for record in protfasta.read_fasta_stream(SIMPLE_FILE, return_list=True):
            assert isinstance(record, list)
            assert len(record) == 2
            break

    def test_count_matches_read_fasta(self):
        ref = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        streamed = list(protfasta.read_fasta_stream(SIMPLE_FILE))
        assert len(streamed) == len(ref)

    def test_content_parity_with_read_fasta(self):
        ref = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        streamed = list(protfasta.read_fasta_stream(SIMPLE_FILE))
        for (h_ref, s_ref), (h_str, s_str) in zip(ref, streamed):
            assert h_ref == h_str
            assert s_ref == s_str

    def test_preserves_order(self):
        streamed = list(protfasta.read_fasta_stream(SIMPLE_FILE))
        assert streamed[0][0] == WASL_HEADER
        assert streamed[0][1] == WASL_SEQ

    def test_header_parser_applied(self):
        def first_word(s):
            return s.split()[0]
        streamed = list(protfasta.read_fasta_stream(SIMPLE_FILE, header_parser=first_word))
        assert streamed[0][0] == WASL_HEADER.split()[0]

    def test_invalid_action_fail_raises(self):
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            list(protfasta.read_fasta_stream(BADCHAR_FILE))

    def test_invalid_action_remove(self):
        ref = protfasta.read_fasta(BADCHAR_FILE, invalid_sequence_action='remove', return_list=True)
        streamed = list(protfasta.read_fasta_stream(BADCHAR_FILE, invalid_sequence_action='remove'))
        assert len(streamed) == len(ref)

    def test_invalid_action_convert_parity(self):
        ref = protfasta.read_fasta(FIXABLE_INVALID_FILE, invalid_sequence_action='convert', return_list=True)
        streamed = list(protfasta.read_fasta_stream(FIXABLE_INVALID_FILE, invalid_sequence_action='convert'))
        assert [list(r) for r in streamed] == ref

    def test_convert_remove_parity(self):
        ref = protfasta.read_fasta(FIXABLE_INVALID_FILE, invalid_sequence_action='convert-remove', return_list=True)
        streamed = list(protfasta.read_fasta_stream(FIXABLE_INVALID_FILE, invalid_sequence_action='convert-remove'))
        assert [list(r) for r in streamed] == ref

    # Note the tests below opt into memory-growing duplicate checks but are not
    # testing the warning that accompanies them, so they pass
    # silence_warnings=True to keep the test output clean. The warning itself is
    # covered by the dedicated tests at the end of this class.

    def test_duplicate_sequence_remove_parity(self):
        ref = protfasta.read_fasta(DUPLICATE_SEQ_FILE, duplicate_sequence_action='remove', return_list=True)
        streamed = list(protfasta.read_fasta_stream(DUPLICATE_SEQ_FILE,
                                                    duplicate_sequence_action='remove',
                                                    silence_warnings=True))
        assert [list(r) for r in streamed] == ref

    def test_duplicate_sequence_fail_raises(self):
        with pytest.raises(ProtfastaException, match='duplicate sequences'):
            list(protfasta.read_fasta_stream(DUPLICATE_SEQ_FILE,
                                             duplicate_sequence_action='fail',
                                             silence_warnings=True))

    def test_duplicate_record_fail_raises(self):
        # duplicate_record_action defaults to 'ignore' (flat memory), so opt in
        # to 'fail' explicitly to exercise duplicate-record detection.
        with pytest.raises(ProtfastaException, match='duplicate entries'):
            list(protfasta.read_fasta_stream(DUPLICATE_RECORD_FILE,
                                             expect_unique_header=False,
                                             duplicate_record_action='fail',
                                             silence_warnings=True))

    def test_eager_validation_bad_kwarg(self):
        # Bad keyword must raise at call time, before any iteration begins.
        with pytest.raises(ProtfastaException, match="keyword 'invalid_sequence_action'"):
            protfasta.read_fasta_stream(SIMPLE_FILE, invalid_sequence_action='nonsense')

    def test_missing_file_raises(self):
        # File-open errors surface when iteration begins.
        with pytest.raises(ProtfastaException, match='Unable to find file'):
            list(protfasta.read_fasta_stream('does_not_exist_12345.fasta'))

    def test_output_filename_tee_parity(self, tmp_path):
        outfile = str(tmp_path / 'streamed.fasta')
        # Fully consume the stream so the tee'd file is complete.
        list(protfasta.read_fasta_stream(SIMPLE_FILE, output_filename=outfile))
        ref = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        readback = protfasta.read_fasta(outfile, return_list=True)
        assert readback == ref

    def test_output_filename_same_as_input_raises(self):
        with pytest.raises(ProtfastaException, match="keyword 'output_filename'"):
            protfasta.read_fasta_stream(SIMPLE_FILE, output_filename=SIMPLE_FILE)

    def test_duplicate_sequence_fail_names_both_headers(self, tmp_path):
        f = tmp_path / 'dup.fasta'
        f.write_text('>first\nACDE\n>other\nFGHI\n>second\nACDE\n')
        with pytest.raises(ProtfastaException, match=r'1\. first\n\n2\. second'):
            list(protfasta.read_fasta_stream(str(f), duplicate_sequence_action='fail', silence_warnings=True))

    def test_duplicate_sequence_remove_keeps_first(self, tmp_path):
        f = tmp_path / 'dup.fasta'
        f.write_text('>first\nACDE\n>other\nFGHI\n>second\nACDE\n>third\nACDE\n')
        streamed = list(protfasta.read_fasta_stream(str(f), duplicate_sequence_action='remove', silence_warnings=True))
        assert streamed == [('first', 'ACDE'), ('other', 'FGHI')]

    def test_alignment_parity(self):
        ref = protfasta.read_fasta(ALIGNED_VALID_FILE, alignment=True, return_list=True)
        streamed = list(protfasta.read_fasta_stream(ALIGNED_VALID_FILE, alignment=True))
        assert [list(r) for r in streamed] == ref

    def test_verbose_summary_at_exhaustion(self, capsys):
        stream = protfasta.read_fasta_stream(
            DUPLICATE_SEQ_FILE,
            duplicate_sequence_action='remove',
            verbose=True,
            silence_warnings=True,
        )
        # Nothing summarised until the stream is consumed.
        assert next(stream)
        assert 'Streamed' not in capsys.readouterr().out
        list(stream)
        captured = capsys.readouterr()
        assert 'Removed 1 of 3 due to duplicate sequences' in captured.out
        assert 'Streamed 2 of 3 records' in captured.out

    # -- memory-growth warning / flat-memory mode -----------------------------

    def test_flat_by_default_no_warning(self):
        """The defaults are memory-flat, so no warning is emitted."""
        import warnings
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            protfasta.read_fasta_stream(SIMPLE_FILE)
        assert not [w for w in caught if "O(number of records)" in str(w.message)]

    def test_warns_when_check_enabled(self):
        """Opting into a duplicate/uniqueness check emits a one-time memory warning."""
        with pytest.warns(UserWarning, match=r"O\(number of records\)"):
            protfasta.read_fasta_stream(SIMPLE_FILE, expect_unique_header=True)

    def test_warns_lists_the_enabled_checks(self):
        """The warning names the specific options that cause the growth."""
        with pytest.warns(UserWarning, match="duplicate_sequence_action"):
            protfasta.read_fasta_stream(
                SIMPLE_FILE,
                expect_unique_header=False,
                duplicate_record_action='ignore',
                duplicate_sequence_action='fail',
            )

    def test_no_warning_when_flat(self):
        """With every check disabled, streaming emits no memory warning."""
        import warnings
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            protfasta.read_fasta_stream(
                SIMPLE_FILE,
                expect_unique_header=False,
                duplicate_record_action='ignore',
                duplicate_sequence_action='ignore',
            )
        assert not [w for w in caught if "O(number of records)" in str(w.message)]

    def test_silence_warnings_suppresses(self):
        """silence_warnings=True suppresses the memory warning even with checks on."""
        import warnings
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            # expect_unique_header=True is a memory-growing check, so without
            # silence_warnings this call does warn (asserted just below)
            protfasta.read_fasta_stream(SIMPLE_FILE, expect_unique_header=True, silence_warnings=True)
        assert not [w for w in caught if "O(number of records)" in str(w.message)]

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            protfasta.read_fasta_stream(SIMPLE_FILE, expect_unique_header=True)
        assert [w for w in caught if "O(number of records)" in str(w.message)]

    def test_flat_options_content_parity(self):
        """Flat streaming yields the same records as read_fasta."""
        import warnings
        ref = protfasta.read_fasta(SIMPLE_FILE, return_list=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            streamed = list(protfasta.read_fasta_stream(
                SIMPLE_FILE,
                expect_unique_header=False,
                duplicate_record_action='ignore',
                duplicate_sequence_action='ignore',
            ))
        assert [list(r) for r in streamed] == ref


# ---------------------------------------------------------------------------
# TestDuplicateRecordsMultiSequenceHeader
# ---------------------------------------------------------------------------
class TestDuplicateRecordsMultiSequenceHeader:
    """A header that appears with several different sequences, one of which
    is then repeated.  The repeat is a duplicate *record* and must be caught
    by read_fasta exactly as read_fasta_stream already caught it."""

    @pytest.fixture
    def multi_seq_file(self, tmp_path):
        f = tmp_path / 'multi.fasta'
        f.write_text('>h\nACDE\n>h\nFGHI\n>h\nFGHI\n>h\nACDE\n>other\nKLMN\n')
        return str(f)

    def test_read_fasta_fail_detects_repeat(self, multi_seq_file):
        with pytest.raises(ProtfastaException, match='duplicate entries'):
            protfasta.read_fasta(multi_seq_file, expect_unique_header=False, duplicate_record_action='fail')

    def test_read_fasta_remove_keeps_first_of_each(self, multi_seq_file):
        result = protfasta.read_fasta(
            multi_seq_file,
            expect_unique_header=False,
            duplicate_record_action='remove',
            return_list=True,
        )
        assert result == [['h', 'ACDE'], ['h', 'FGHI'], ['other', 'KLMN']]

    def test_stream_agrees_with_read_fasta(self, multi_seq_file):
        ref = protfasta.read_fasta(
            multi_seq_file,
            expect_unique_header=False,
            duplicate_record_action='remove',
            return_list=True,
        )
        streamed = list(protfasta.read_fasta_stream(
            multi_seq_file,
            duplicate_record_action='remove',
            return_list=True,
            silence_warnings=True,
        ))
        assert streamed == ref

    def test_stream_fail_detects_repeat(self, multi_seq_file):
        with pytest.raises(ProtfastaException, match='duplicate entries'):
            list(protfasta.read_fasta_stream(multi_seq_file, duplicate_record_action='fail', silence_warnings=True))

    def test_unique_headers_make_record_check_a_no_op(self):
        # With expect_unique_header=True the record pass is skipped as
        # redundant; the result must be identical to running it.
        a = protfasta.read_fasta(SIMPLE_FILE, duplicate_record_action='remove', return_list=True)
        b = protfasta.read_fasta(SIMPLE_FILE, expect_unique_header=False, duplicate_record_action='remove', return_list=True)
        assert a == b

    def test_unique_headers_verbose_still_reports_record_stage(self, capsys):
        protfasta.read_fasta(SIMPLE_FILE, duplicate_record_action='remove', verbose=True)
        assert 'duplicate records' in capsys.readouterr().out

    def test_stream_warning_omits_record_action_when_headers_unique(self):
        # the record check is skipped when headers are unique, so it must
        # not be blamed for memory growth in the warning
        with pytest.warns(UserWarning) as caught:
            protfasta.read_fasta_stream(SIMPLE_FILE, expect_unique_header=True, duplicate_record_action='remove')
        msgs = ' '.join(str(w.message) for w in caught)
        assert 'expect_unique_header=True' in msgs
        # the remedy text always mentions duplicate_record_action='ignore';
        # what must be absent is the *enabled* action being blamed
        assert "duplicate_record_action='remove'" not in msgs


# ---------------------------------------------------------------------------
# TestEncoding
# ---------------------------------------------------------------------------
class TestEncoding:
    """Byte-order marks and non-UTF-8 bytes must never lose data or escape
    as a UnicodeError."""

    @pytest.fixture
    def bom_file(self, tmp_path):
        f = tmp_path / 'bom.fasta'
        f.write_bytes(b'\xef\xbb\xbf>h1\nACDE\n>h2\nFGHI\n')
        return str(f)

    @pytest.fixture
    def latin1_file(self, tmp_path):
        # 'prot\xe9ine' is Latin-1, not valid UTF-8
        f = tmp_path / 'latin1.fasta'
        f.write_bytes(b'>prot\xe9ine A\nACDE\n>plain\nFGHI\n')
        return str(f)

    @pytest.fixture
    def bad_byte_in_seq_file(self, tmp_path):
        f = tmp_path / 'badseq.fasta'
        f.write_bytes(b'>h1\nAC\xe9DE\n>h2\nFGHI\n')
        return str(f)

    def test_bom_first_record_kept(self, bom_file):
        # Regression: the BOM used to hide the first '>' and silently drop h1
        assert protfasta.read_fasta(bom_file) == {'h1': 'ACDE', 'h2': 'FGHI'}

    def test_bom_first_record_kept_streaming(self, bom_file):
        assert list(protfasta.read_fasta_stream(bom_file)) == [('h1', 'ACDE'), ('h2', 'FGHI')]

    def test_bom_not_stripped_from_later_records(self, tmp_path):
        # only a *leading* BOM is a BOM; elsewhere U+FEFF is just data
        f = tmp_path / 'inner.fasta'
        f.write_bytes(b'>h1\nACDE\n>\xef\xbb\xbfh2\nFGHI\n')
        result = protfasta.read_fasta(str(f))
        assert '\ufeffh2' in result

    def test_latin1_header_reads_without_decode_error(self, latin1_file):
        result = protfasta.read_fasta(latin1_file)
        assert len(result) == 2
        assert 'plain' in result

    def test_latin1_header_roundtrips_byte_for_byte(self, latin1_file, tmp_path):
        result = protfasta.read_fasta(latin1_file, return_list=True)
        out = tmp_path / 'out.fasta'
        protfasta.write_fasta(result, out)
        assert b'>prot\xe9ine A\n' in out.read_bytes()
        assert protfasta.read_fasta(str(out), return_list=True) == result

    def test_latin1_header_streams_and_tees(self, latin1_file, tmp_path):
        out = tmp_path / 'out.fasta'
        streamed = list(protfasta.read_fasta_stream(latin1_file, output_filename=out))
        assert len(streamed) == 2
        assert b'>prot\xe9ine A\n' in out.read_bytes()

    def test_bad_byte_in_sequence_fails_as_invalid_residue(self, bad_byte_in_seq_file):
        with pytest.raises(ProtfastaException, match='invalid amino acid') as exc:
            protfasta.read_fasta(bad_byte_in_seq_file)
        # the message must itself be printable (no surrogates left in it)
        str(exc.value).encode('utf-8')

    def test_bad_byte_in_sequence_fails_streaming(self, bad_byte_in_seq_file):
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            list(protfasta.read_fasta_stream(bad_byte_in_seq_file))

    def test_bad_byte_in_sequence_removed(self, bad_byte_in_seq_file):
        assert protfasta.read_fasta(bad_byte_in_seq_file, invalid_sequence_action='remove') == {'h2': 'FGHI'}

    def test_bad_byte_in_sequence_ignored_and_roundtripped(self, bad_byte_in_seq_file, tmp_path):
        result = protfasta.read_fasta(bad_byte_in_seq_file, invalid_sequence_action='ignore')
        assert len(result) == 2
        out = tmp_path / 'out.fasta'
        protfasta.write_fasta(result, out)
        assert b'AC\xe9DE' in out.read_bytes()

    def test_bad_byte_duplicate_messages_are_printable(self, tmp_path):
        f = tmp_path / 'dup.fasta'
        f.write_bytes(b'>h\xe9\nACDE\n>h\xe9\nACDE\n')
        with pytest.raises(ProtfastaException) as exc:
            protfasta.read_fasta(str(f), expect_unique_header=False, duplicate_record_action='fail')
        str(exc.value).encode('utf-8')
        with pytest.raises(ProtfastaException) as exc:
            protfasta.read_fasta(str(f))
        str(exc.value).encode('utf-8')

    def test_utf8_header_preserved(self, tmp_path):
        f = tmp_path / 'utf8.fasta'
        f.write_text('>protéine β\nACDE\n', encoding='utf-8')
        result = protfasta.read_fasta(str(f))
        assert result == {'protéine β': 'ACDE'}
        out = tmp_path / 'out.fasta'
        protfasta.write_fasta(result, out)
        assert out.read_text(encoding='utf-8') == '>protéine β\nACDE\n\n'

    def test_printable_helper(self):
        assert _utilities._printable('plain') == 'plain'
        assert _utilities._printable('é') == 'é'
        assert _utilities._printable('a\udce9b') == 'a\\udce9b'


# ---------------------------------------------------------------------------
# TestParserEdgeCases
# ---------------------------------------------------------------------------
class TestParserEdgeCases:
    """Line-level edge cases in the shared parsing engine."""

    def test_lines_without_newlines(self):
        result = _io._parse_fasta_all(['>h1', 'ACD', 'EFG', '>h2', 'HIK'])
        assert result == [['h1', 'ACDEFG'], ['h2', 'HIK']]

    def test_crlf_lines(self):
        result = _io._parse_fasta_all(['>h1\r\n', 'ACD\r\n', 'EFG\r\n'])
        assert result == [['h1', 'ACDEFG']]

    def test_crlf_file_on_disk(self, tmp_path):
        f = tmp_path / 'crlf.fasta'
        f.write_bytes(b'>h1\r\nACD\r\nEFG\r\n>h2\r\nHIK\r\n')
        assert protfasta.read_fasta(str(f)) == {'h1': 'ACDEFG', 'h2': 'HIK'}
        assert list(protfasta.read_fasta_stream(str(f))) == [('h1', 'ACDEFG'), ('h2', 'HIK')]

    def test_trailing_whitespace_stripped(self):
        result = _io._parse_fasta_all(['>h1   \n', 'ACD  \t\n', 'EFG\n'])
        assert result == [['h1', 'ACDEFG']]

    def test_interior_whitespace_preserved_for_validation(self):
        # interior whitespace is data (an invalid residue), not formatting
        result = _io._parse_fasta_all(['>h1\n', 'AC D\n'])
        assert result == [['h1', 'AC D']]

    def test_whitespace_only_lines_skipped(self):
        result = _io._parse_fasta_all(['>h1\n', '   \n', 'ACD\n', '\t\n', 'EFG\n'])
        assert result == [['h1', 'ACDEFG']]

    def test_leading_junk_before_first_header_fails(self):
        # content before the first header is an error unless asked for (see
        # TestLeadingContentAction)
        with pytest.raises(ProtfastaException, match='before the first header'):
            _io._parse_fasta_all(['junk\n', 'more junk\n', '>h1\n', 'ACD\n'])

    def test_leading_junk_before_first_header_skipped_with_remove(self):
        result = _io._parse_fasta_all(['junk\n', 'more junk\n', '>h1\n', 'ACD\n'],
                                      leading_content_action='remove')
        assert result == [['h1', 'ACD']]

    def test_header_without_sequence_skipped_with_remove(self):
        # empty records are only dropped when asked for (the default is to fail;
        # see TestEmptySequenceAction)
        result = _io._parse_fasta_all(['>empty\n', '>h1\n', 'ACD\n', '>trailing_empty\n'],
                                      empty_sequence_action='remove')
        assert result == [['h1', 'ACD']]

    def test_lowercase_uppercased(self):
        result = _io._parse_fasta_all(['>h1\n', 'acd\n', 'Efg\n'])
        assert result == [['h1', 'ACDEFG']]

    def test_empty_header_allowed(self):
        result = _io._parse_fasta_all(['>\n', 'ACD\n'])
        assert result == [['', 'ACD']]

    def test_gt_inside_sequence_line_is_data(self):
        result = _io._parse_fasta_all(['>h1\n', 'AC>D\n'])
        assert result == [['h1', 'AC>D']]

    def test_indented_header_is_not_a_header(self):
        result = _io._parse_fasta_all(['>h1\n', 'ACD\n', '  >h2\n', 'EFG\n'])
        assert result == [['h1', 'ACD  >H2EFG']]

    def test_no_trailing_newline_at_eof(self, tmp_path):
        f = tmp_path / 'eof.fasta'
        f.write_bytes(b'>h1\nACD\nEFG')
        assert protfasta.read_fasta(str(f)) == {'h1': 'ACDEFG'}

    def test_duplicate_header_reported_immediately_in_stream(self, tmp_path):
        f = tmp_path / 'dup.fasta'
        f.write_text('>h1\nACD\n>h1\nEFG\n>h2\nHIK\n')
        stream = protfasta.read_fasta_stream(str(f), expect_unique_header=True, silence_warnings=True)
        assert next(stream) == ('h1', 'ACD')
        with pytest.raises(ProtfastaException, match='duplicate header'):
            next(stream)

    def test_iter_fasta_wrapper(self):
        assert list(_io._iter_fasta(SIMPLE_FILE))[0] == (WASL_HEADER, WASL_SEQ)

    def test_gc_state_restored_after_parse(self):
        import gc
        assert gc.isenabled()
        _io.internal_parse_fasta_file(SIMPLE_FILE)
        assert gc.isenabled()

    def test_gc_state_restored_after_failed_parse(self):
        import gc
        with pytest.raises(ProtfastaException, match='duplicate header'):
            _io.internal_parse_fasta_file(DUPLICATE_RECORD_FILE, expect_unique_header=True)
        assert gc.isenabled()

    def test_gc_left_disabled_if_caller_disabled_it(self):
        import gc
        gc.disable()
        try:
            _io.internal_parse_fasta_file(SIMPLE_FILE)
            assert not gc.isenabled()
        finally:
            gc.enable()


# ---------------------------------------------------------------------------
# TestConverter
# ---------------------------------------------------------------------------
class TestConverter:
    """The shared converter built by _make_converter."""

    def test_builtin_matches_convert_to_valid(self):
        convert = _utilities._make_converter()
        for seq in ['ACDB', 'A--CD', 'A C D', 'BUXZ*', 'ACDEF']:
            assert convert(seq) == _utilities.convert_to_valid(seq)

    def test_builtin_alignment_matches_convert_to_valid(self):
        convert = _utilities._make_converter(alignment=True)
        for seq in ['ACDB', 'A--CD', 'A C D', 'BUXZ*-', 'ACDEF']:
            assert convert(seq) == _utilities.convert_to_valid(seq, alignment=True)

    def test_custom_single_char(self):
        convert = _utilities._make_converter({'.': 'A', '-': ''})
        assert convert('G.H-I') == 'GAHI'

    def test_custom_multi_char(self):
        convert = _utilities._make_converter({'..': 'A'})
        assert convert('G..H') == 'GAH'
        assert convert('G.H') == 'G.H'

    def test_reusable(self):
        convert = _utilities._make_converter({'.': 'A'})
        assert [convert(s) for s in ['.', '..', 'A']] == ['A', 'AA', 'A']

    def test_convert_invalid_sequences_counts_only_changed(self):
        data = [['h1', 'ACD'], ['h2', 'AC.'], ['h3', '..']]
        _, count = _utilities.convert_invalid_sequences(data, {'.': 'D'})
        assert count == 2
        assert [d[1] for d in data] == ['ACD', 'ACD', 'DD']

    def test_convert_invalid_sequences_identity_mapping_not_counted(self):
        data = [['h1', 'ACD']]
        _, count = _utilities.convert_invalid_sequences(data, {'A': 'A'})
        assert count == 0

    def test_read_fasta_convert_with_multi_char_custom_dict(self, tmp_path):
        f = tmp_path / 'in.fasta'
        f.write_text('>h1\nACXXD\n')
        result = protfasta.read_fasta(str(f), invalid_sequence_action='convert', correction_dictionary={'XX': 'G'})
        assert result == {'h1': 'ACGD'}

    def test_read_fasta_rejects_bad_correction_dictionary_before_reading(self):
        with pytest.raises(ProtfastaException, match='non-empty'):
            protfasta.read_fasta('/definitely/not/a/file.fasta', invalid_sequence_action='convert', correction_dictionary={'': 'A'})

    def test_conversion_keys(self):
        assert _utilities._conversion_keys() == tuple(_configs.STANDARD_CONVERSION)
        assert _utilities._conversion_keys(alignment=True) == tuple(_configs.STANDARD_CONVERSION_WITH_GAP)
        assert _utilities._conversion_keys({}) == tuple(_configs.STANDARD_CONVERSION)
        assert _utilities._conversion_keys({'.': 'A', 'XX': 'G'}) == ('.', 'XX')
        assert _utilities._conversion_keys({'.': 'A'}, alignment=True) == ('.',)

    def test_empty_correction_dictionary_means_builtin_table(self, tmp_path):
        f = tmp_path / 'in.fasta'
        f.write_text('>h1\nACDB*\n')
        assert protfasta.read_fasta(str(f), invalid_sequence_action='convert', correction_dictionary={}) == {'h1': 'ACDN'}


# ---------------------------------------------------------------------------
# TestBatchedValidation
# ---------------------------------------------------------------------------
class TestBatchedValidation:
    """The dataset-level validation and conversion helpers examine records
    in batches of ``_BATCH``, only dropping to per-record checks for a batch
    that needs them; an offender must be handled wherever it sits."""

    B = _utilities._BATCH
    N = B * 2 + 7
    POSITIONS = [0, B - 1, B, B + 1, 2 * B, N - 1]
    CLEAN = 'ACDEFGHIK' * 3

    @classmethod
    def _clean(cls):
        return [['h%d' % i, cls.CLEAN] for i in range(cls.N)]

    @pytest.mark.parametrize('pos', POSITIONS)
    def test_fail_reports_offender_at_any_position(self, pos):
        data = self._clean()
        data[pos][1] = 'ACDEF*GHIK'
        with pytest.raises(ProtfastaException, match=r'invalid amino acid: \*') as exc:
            _utilities.fail_on_invalid_sequences(data)
        assert '>h%d\n' % pos in str(exc.value)

    def test_fail_reports_first_offender_in_dataset_order(self):
        data = self._clean()
        data[self.N - 1][1] = 'ACD*'
        data[3][1] = 'ACD.'
        with pytest.raises(ProtfastaException, match=r'invalid amino acid: \.'):
            _utilities.fail_on_invalid_sequences(data)

    def test_fail_passes_clean_data(self):
        _utilities.fail_on_invalid_sequences(self._clean())

    @pytest.mark.parametrize('bad', ['ACD*', 'ACDÉ', 'acd'])
    @pytest.mark.parametrize('pos', POSITIONS)
    def test_remove_drops_only_offender(self, pos, bad):
        data = self._clean()
        data[pos][1] = bad
        result = _utilities.remove_invalid_sequences(data)
        assert [e[0] for e in result] == ['h%d' % i for i in range(self.N) if i != pos]

    def test_remove_keeps_everything_when_clean(self):
        data = self._clean()
        assert _utilities.remove_invalid_sequences(data) == data

    def test_alignment_flag_respected_in_batches(self):
        data = self._clean()
        data[self.N // 2][1] = 'AC--D'
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            _utilities.fail_on_invalid_sequences(data)
        _utilities.fail_on_invalid_sequences(data, alignment=True)
        assert len(_utilities.remove_invalid_sequences(data)) == self.N - 1
        assert len(_utilities.remove_invalid_sequences(data, alignment=True)) == self.N

    @pytest.mark.parametrize('pos', POSITIONS)
    def test_convert_touches_only_records_that_need_it(self, pos):
        data = self._clean()
        data[pos][1] = 'ACDB'
        _, count = _utilities.convert_invalid_sequences(data)
        assert count == 1
        assert data[pos][1] == 'ACDN'
        assert all(e[1] == self.CLEAN for i, e in enumerate(data) if i != pos)

    def test_convert_leaves_clean_data_untouched(self):
        data = self._clean()
        originals = [e[1] for e in data]
        _, count = _utilities.convert_invalid_sequences(data)
        assert count == 0
        assert all(e[1] is o for e, o in zip(data, originals))

    def test_convert_multi_char_key_spanning_batch_boundary_is_not_a_match(self):
        # 'XX' must not be matched across the join of two adjacent sequences
        data = self._clean()
        data[self.B - 1][1] = 'ACDX'
        data[self.B][1] = 'XACD'
        _, count = _utilities.convert_invalid_sequences(data, {'XX': 'G'})
        assert count == 0
        assert (data[self.B - 1][1], data[self.B][1]) == ('ACDX', 'XACD')

    def test_convert_multi_char_key_in_a_later_batch(self):
        data = self._clean()
        data[self.N - 1][1] = 'AXXD'
        _, count = _utilities.convert_invalid_sequences(data, {'XX': 'G'})
        assert count == 1
        assert data[-1][1] == 'AGD'

    def test_read_fasta_and_stream_agree_across_batch_boundary(self, tmp_path):
        f = tmp_path / 'big.fasta'
        f.write_text(''.join('>h%d\n%s\n' % (i, 'ACDB.' if i == self.B else 'ACDEF') for i in range(self.N)))
        for action in ('remove', 'convert-ignore', 'convert-remove'):
            ref = protfasta.read_fasta(str(f), invalid_sequence_action=action, return_list=True)
            streamed = [list(r) for r in protfasta.read_fasta_stream(str(f), invalid_sequence_action=action)]
            assert streamed == ref, action
        for action in ('fail', 'convert'):
            with pytest.raises(ProtfastaException, match='>h%d' % self.B):
                protfasta.read_fasta(str(f), invalid_sequence_action=action)


# ---------------------------------------------------------------------------
# TestWriteFastaAtomicity
# ---------------------------------------------------------------------------
class TestWriteFastaAtomicity:
    """write_fasta validates everything before touching the filesystem."""

    def test_empty_sequence_does_not_create_file(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='is empty'):
            protfasta.write_fasta({'h1': 'ACDE', 'h2': ''}, outfile)
        assert not outfile.exists()

    def test_empty_sequence_does_not_truncate_existing_file(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta({'keep': 'ACDE'}, outfile)
        with pytest.raises(ProtfastaException, match='is empty'):
            protfasta.write_fasta({'h1': 'FGHI', 'h2': ''}, outfile)
        assert protfasta.read_fasta(outfile) == {'keep': 'ACDE'}

    def test_empty_sequence_does_not_partially_append(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta({'keep': 'ACDE'}, outfile)
        with pytest.raises(ProtfastaException, match='is empty'):
            protfasta.write_fasta([['h1', 'FGHI'], ['h2', '']], outfile, append_to_fasta=True)
        assert protfasta.read_fasta(outfile) == {'keep': 'ACDE'}

    def test_bad_list_element_does_not_create_file(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='2-position sublist'):
            protfasta.write_fasta([['h1', 'ACDE'], ['h2']], outfile)
        assert not outfile.exists()

    def test_unwritable_path_is_protfasta_exception(self, tmp_path):
        with pytest.raises(ProtfastaException, match='Unable to open file for writing'):
            protfasta.write_fasta({'h1': 'ACDE'}, tmp_path / 'no_such_dir' / 'out.fasta')

    def test_read_fasta_unwritable_output_is_protfasta_exception(self, tmp_path):
        with pytest.raises(ProtfastaException, match='Unable to open file for writing'):
            protfasta.read_fasta(SIMPLE_FILE, output_filename=tmp_path / 'no_such_dir' / 'out.fasta')


# ---------------------------------------------------------------------------
# TestStreamRobustness
# ---------------------------------------------------------------------------
class TestStreamRobustness:
    """File-handling edge cases specific to read_fasta_stream."""

    def test_missing_file_raises_at_call_time(self):
        # no need to iterate - a missing input is an argument error
        with pytest.raises(ProtfastaException, match='Unable to find file'):
            protfasta.read_fasta_stream('does_not_exist_12345.fasta')

    def test_missing_input_does_not_create_output(self, tmp_path):
        out = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='Unable to find file'):
            list(protfasta.read_fasta_stream('does_not_exist_12345.fasta', output_filename=out))
        assert not out.exists()

    def test_directory_input_does_not_create_output(self, tmp_path):
        out = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='Unable to read file'):
            list(protfasta.read_fasta_stream(str(tmp_path), output_filename=out))
        assert not out.exists()

    def test_unwritable_output_is_protfasta_exception(self, tmp_path):
        with pytest.raises(ProtfastaException, match='Unable to open file for writing'):
            list(protfasta.read_fasta_stream(SIMPLE_FILE, output_filename=tmp_path / 'no_such_dir' / 'out.fasta'))

    def test_symlinked_output_same_as_input_raises(self, tmp_path):
        link = tmp_path / 'link.fasta'
        try:
            os.symlink(SIMPLE_FILE, link)
        except (OSError, NotImplementedError):
            pytest.skip('symlinks not supported here')
        with pytest.raises(ProtfastaException, match='must differ'):
            protfasta.read_fasta_stream(SIMPLE_FILE, output_filename=link)

    def test_hard_linked_output_same_as_input_raises(self, tmp_path):
        # Regression: a hard link has a different real path, so the old
        # path comparison let the stream truncate its own input to zero bytes
        src = tmp_path / 'in.fasta'
        src.write_bytes(Path(SIMPLE_FILE).read_bytes())
        link = tmp_path / 'hard.fasta'
        try:
            os.link(src, link)
        except (OSError, NotImplementedError):
            pytest.skip('hard links not supported here')
        with pytest.raises(ProtfastaException, match='must differ'):
            protfasta.read_fasta_stream(str(src), output_filename=link)
        assert src.read_bytes() == Path(SIMPLE_FILE).read_bytes()

    def test_case_variant_output_same_as_input_raises(self, tmp_path):
        # On a case-insensitive filesystem (the macOS and Windows default)
        # 'Data.fasta' and 'data.fasta' are the same file
        src = tmp_path / 'Data.fasta'
        src.write_bytes(Path(SIMPLE_FILE).read_bytes())
        variant = tmp_path / 'data.fasta'
        if not variant.exists():
            pytest.skip('filesystem is case-sensitive')
        with pytest.raises(ProtfastaException, match='must differ'):
            protfasta.read_fasta_stream(str(src), output_filename=variant)
        assert src.read_bytes() == Path(SIMPLE_FILE).read_bytes()

    def test_same_file_helper(self, tmp_path):
        a = tmp_path / 'a.fasta'
        b = tmp_path / 'b.fasta'
        a.write_text('>h\nA\n')
        b.write_text('>h\nA\n')
        assert _io._same_file(a, a)
        assert _io._same_file(a, tmp_path / '.' / 'a.fasta')
        assert not _io._same_file(a, b)  # identical content, different file
        assert not _io._same_file(a, tmp_path / 'missing.fasta')

    def test_tee_output_identical_to_write_fasta(self, tmp_path):
        a = tmp_path / 'stream.fasta'
        b = tmp_path / 'write.fasta'
        records = list(protfasta.read_fasta_stream(SIMPLE_FILE, output_filename=a, return_list=True))
        protfasta.write_fasta(records, b)
        assert a.read_bytes() == b.read_bytes()

    def test_input_handle_closed_after_exhaustion(self, tmp_path, monkeypatch):
        import gc

        # keep hold of the handle the stream opens, so its state can be checked
        opened = []
        real_open_fasta = _io._open_fasta

        def recording_open_fasta(filename):
            handle = real_open_fasta(filename)
            opened.append(handle)
            return handle

        monkeypatch.setattr(_io, '_open_fasta', recording_open_fasta)

        stream = protfasta.read_fasta_stream(SIMPLE_FILE)
        assert next(stream)
        assert len(opened) == 1 and not opened[0].closed
        list(stream)
        assert opened[0].closed
        gc.collect()
        # generator is finished; closing again is a no-op and must not raise
        stream.close()

    def test_partial_consumption_then_close_completes_output_so_far(self, tmp_path):
        out = tmp_path / 'partial.fasta'
        stream = protfasta.read_fasta_stream(SIMPLE_FILE, output_filename=out)
        first = next(stream)
        stream.close()
        assert protfasta.read_fasta(out, return_list=True) == [list(first)]


# ---------------------------------------------------------------------------
# TestReadFastaStreamParity
# ---------------------------------------------------------------------------
class TestReadFastaStreamParity:
    """read_fasta and read_fasta_stream must agree wherever both succeed."""

    FILES = [
        SIMPLE_FILE, DUPLICATE_RECORD_FILE, DUPLICATE_SEQ_FILE, BADCHAR_FILE,
        NONSTANDARD_FILE, FIXABLE_INVALID_FILE, UNFIXABLE_INVALID_FILE,
        ALIGNED_VALID_FILE, ALIGNED_CONVERTABLE_FILE, ALIGNED_UNCONVERTABLE_FILE,
    ]
    ACTIONS = ['ignore', 'fail', 'remove', 'convert', 'convert-ignore', 'convert-remove']

    @pytest.mark.parametrize('alignment', [False, True])
    @pytest.mark.parametrize('action', ACTIONS)
    def test_parity_over_all_test_files(self, action, alignment):
        for fn in self.FILES:
            kwargs = dict(
                expect_unique_header=False,
                duplicate_record_action='remove',
                duplicate_sequence_action='remove',
                invalid_sequence_action=action,
                alignment=alignment,
                return_list=True,
            )
            try:
                ref = protfasta.read_fasta(fn, **kwargs)
            except ProtfastaException:
                with pytest.raises(ProtfastaException, match='invalid amino acid'):
                    list(protfasta.read_fasta_stream(fn, silence_warnings=True, **kwargs))
                continue
            streamed = list(protfasta.read_fasta_stream(fn, silence_warnings=True, **kwargs))
            assert streamed == ref, fn


# ---------------------------------------------------------------------------
# TestEmptySequenceAction
# ---------------------------------------------------------------------------
class TestEmptySequenceAction:
    """Headers with no sequence after them (empty_sequence_action).

    These used to be dropped silently by the parser. They now fail by
    default, and can be removed or kept explicitly.
    """

    # a header with no sequence in the middle of the file and at the very end
    CONTENT = '>good\nACD\n>empty_middle\n>also_good\nEFG\n>empty_end\n'

    @pytest.fixture
    def empty_file(self, tmp_path):
        f = tmp_path / 'empty_records.fasta'
        f.write_text(self.CONTENT)
        return str(f)

    def test_parser_yields_empty_records(self):
        records = list(_io._iter_fasta_lines(self.CONTENT.splitlines()))
        assert records == [('good', 'ACD'), ('empty_middle', ''), ('also_good', 'EFG'), ('empty_end', '')]

    def test_read_fasta_fails_by_default(self, empty_file):
        with pytest.raises(ProtfastaException, match='empty_middle'):
            protfasta.read_fasta(empty_file)

    def test_trailing_empty_record_fails(self, tmp_path):
        f = tmp_path / 'trailing_empty.fasta'
        f.write_text('>good\nACD\n>empty_end\n')
        with pytest.raises(ProtfastaException, match='empty_end'):
            protfasta.read_fasta(str(f))

    def test_read_fasta_remove(self, empty_file):
        assert protfasta.read_fasta(empty_file, empty_sequence_action='remove') == {'good': 'ACD', 'also_good': 'EFG'}

    def test_read_fasta_ignore(self, empty_file):
        result = protfasta.read_fasta(empty_file, empty_sequence_action='ignore', return_list=True)
        assert result == [['good', 'ACD'], ['empty_middle', ''], ['also_good', 'EFG'], ['empty_end', '']]

    def test_read_fasta_remove_verbose_reports_count(self, empty_file, capsys):
        protfasta.read_fasta(empty_file, empty_sequence_action='remove', verbose=True)
        assert 'Removed 2 records with no sequence' in capsys.readouterr().out

    def test_remove_happens_before_unique_header_check(self, tmp_path):
        # an empty record that shares a header with a real one is dropped
        # before the uniqueness check, exactly as the old parser did
        f = tmp_path / 'empty_then_same_header.fasta'
        f.write_text('>a\n>a\nACD\n')
        assert protfasta.read_fasta(str(f), empty_sequence_action='remove') == {'a': 'ACD'}

        # ...whereas a kept empty record does count as a duplicate header
        with pytest.raises(ProtfastaException, match='duplicate header'):
            protfasta.read_fasta(str(f), empty_sequence_action='ignore')

    def test_stream_fails_at_the_empty_record(self, empty_file):
        stream = protfasta.read_fasta_stream(empty_file)
        assert next(stream) == ('good', 'ACD')
        with pytest.raises(ProtfastaException, match='empty_middle'):
            next(stream)

    def test_stream_remove(self, empty_file):
        records = list(protfasta.read_fasta_stream(empty_file, empty_sequence_action='remove'))
        assert records == [('good', 'ACD'), ('also_good', 'EFG')]

    def test_stream_ignore(self, empty_file):
        records = list(protfasta.read_fasta_stream(empty_file, empty_sequence_action='ignore'))
        assert records == [('good', 'ACD'), ('empty_middle', ''), ('also_good', 'EFG'), ('empty_end', '')]

    def test_stream_remove_verbose_reports_count(self, empty_file, capsys):
        list(protfasta.read_fasta_stream(empty_file, empty_sequence_action='remove', verbose=True))
        assert 'Removed 2 of 4 records with no sequence' in capsys.readouterr().out

    @pytest.mark.parametrize('action', ['fail', 'remove', 'ignore'])
    def test_read_fasta_and_stream_agree(self, empty_file, action):
        try:
            ref = protfasta.read_fasta(empty_file, empty_sequence_action=action, return_list=True)
        except ProtfastaException:
            with pytest.raises(ProtfastaException, match='no sequence after it'):
                list(protfasta.read_fasta_stream(empty_file, empty_sequence_action=action, return_list=True))
            return
        streamed = list(protfasta.read_fasta_stream(empty_file, empty_sequence_action=action, return_list=True))
        assert streamed == ref

    def test_files_without_empty_records_unaffected(self):
        assert protfasta.read_fasta(SIMPLE_FILE) == protfasta.read_fasta(SIMPLE_FILE, empty_sequence_action='remove')

    @pytest.mark.parametrize('bad_action', ['skip', 'FAIL', None, ''])
    def test_invalid_action_rejected(self, empty_file, bad_action):
        with pytest.raises(ProtfastaException, match='empty_sequence_action'):
            protfasta.read_fasta(empty_file, empty_sequence_action=bad_action)
        with pytest.raises(ProtfastaException, match='empty_sequence_action'):
            protfasta.read_fasta_stream(empty_file, empty_sequence_action=bad_action)

    def test_ignore_with_output_filename_rejected_up_front(self, empty_file, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='output_filename'):
            protfasta.read_fasta(empty_file, empty_sequence_action='ignore', output_filename=str(outfile))
        with pytest.raises(ProtfastaException, match='output_filename'):
            protfasta.read_fasta_stream(empty_file, empty_sequence_action='ignore', output_filename=str(outfile))
        assert not outfile.exists()

    def test_remove_with_output_filename_round_trips(self, empty_file, tmp_path):
        outfile = tmp_path / 'out.fasta'
        protfasta.read_fasta(empty_file, empty_sequence_action='remove', output_filename=str(outfile))
        assert protfasta.read_fasta(str(outfile)) == {'good': 'ACD', 'also_good': 'EFG'}


# ---------------------------------------------------------------------------
# TestLeadingContentAction
# ---------------------------------------------------------------------------
class TestLeadingContentAction:
    """Content before the first header (leading_content_action).

    This used to be discarded silently by the parser, which meant a file
    with no recognisable header at all (gzipped, UTF-16, not FASTA) read
    as zero records without complaint. It now fails by default, and can
    be discarded explicitly.
    """

    # two lines of content, with a blank line among them, before the first header
    CONTENT = 'junk\n\nmore junk\n>a\nACD\n>b\nEFG\n'
    RECORDS = [['a', 'ACD'], ['b', 'EFG']]

    # files whose first non-blank line is not a header, and the (repr-quoted)
    # text the error message should show for each
    NOT_FASTA = {
        'headerless': (b'ACDEFGHIK\nLMNPQ\n', "line 1: 'ACDEFGHIK'"),
        'gzipped': (gzip.compress(b'>a\nACD\n>b\nEFG\n'), 'line 1: '),
        'utf16': ('>a\nACD\n'.encode('utf-16'), 'line 1: '),
        'double_bom': (b'\xef\xbb\xbf\xef\xbb\xbf>a\nACD\n', 'line 1: '),
        'indented_first_header': (b' >a\nACD\n>b\nACD\n', "line 1: ' >a'"),
        'blank_lines_then_content': (b'\n\n  \nACD\n>a\nACD\n', "line 4: 'ACD'"),
    }

    @pytest.fixture
    def leading_file(self, tmp_path):
        f = tmp_path / 'leading_content.fasta'
        f.write_text(self.CONTENT)
        return str(f)

    def test_skip_helper_returns_lines_from_first_header(self):
        lines, n_discarded = _io._skip_leading_content(self.CONTENT.splitlines(keepends=True), 'remove')
        assert list(lines) == ['>a\n', 'ACD\n', '>b\n', 'EFG\n']
        assert n_discarded == 2

    def test_skip_helper_no_header_at_all(self):
        lines, n_discarded = _io._skip_leading_content(['ACD\n', '\n', 'EFG\n'], 'remove')
        assert list(lines) == []
        assert n_discarded == 2

    def test_skip_helper_leaves_clean_input_untouched(self):
        content = ['\n', '>a\n', 'ACD\n']
        lines, n_discarded = _io._skip_leading_content(content, 'fail')
        assert list(lines) == ['>a\n', 'ACD\n']
        assert n_discarded == 0

    def test_read_fasta_fails_by_default(self, leading_file):
        with pytest.raises(ProtfastaException, match="before the first header \\(line 1: 'junk'\\)"):
            protfasta.read_fasta(leading_file)

    def test_stream_fails_before_any_record(self, leading_file):
        stream = protfasta.read_fasta_stream(leading_file)
        with pytest.raises(ProtfastaException, match="before the first header \\(line 1: 'junk'\\)"):
            next(stream)

    @pytest.mark.parametrize('case', sorted(NOT_FASTA))
    def test_not_fasta_fails_in_both_readers(self, tmp_path, case):
        content, quoted = self.NOT_FASTA[case]
        f = tmp_path / 'not_fasta'
        f.write_bytes(content)
        for read in (protfasta.read_fasta, lambda name: list(protfasta.read_fasta_stream(name))):
            with pytest.raises(ProtfastaException) as excinfo:
                read(str(f))
            message = str(excinfo.value)
            assert 'before the first header' in message
            assert quoted in message
            # binary content must not make the message unprintable
            message.encode('utf-8')

    def test_long_line_is_truncated_in_message(self, tmp_path):
        f = tmp_path / 'long.fasta'
        f.write_text('A' * 1000 + '\n>a\nACD\n')
        with pytest.raises(ProtfastaException) as excinfo:
            protfasta.read_fasta(str(f))
        assert repr('A' * _io._MAX_QUOTED_LINE_LENGTH) + '...' in str(excinfo.value)
        assert 'A' * (_io._MAX_QUOTED_LINE_LENGTH + 1) not in str(excinfo.value)

    def test_read_fasta_remove(self, leading_file):
        assert protfasta.read_fasta(leading_file, leading_content_action='remove', return_list=True) == self.RECORDS

    def test_stream_remove(self, leading_file):
        records = list(protfasta.read_fasta_stream(leading_file, leading_content_action='remove', return_list=True))
        assert records == self.RECORDS

    def test_remove_on_headerless_file_gives_no_records(self, tmp_path):
        f = tmp_path / 'headerless.fasta'
        f.write_text('ACD\nEFG\n')
        assert protfasta.read_fasta(str(f), leading_content_action='remove') == {}
        assert list(protfasta.read_fasta_stream(str(f), leading_content_action='remove')) == []

    def test_read_fasta_remove_verbose_reports_count(self, leading_file, capsys):
        protfasta.read_fasta(leading_file, leading_content_action='remove', verbose=True)
        assert 'Removed 2 lines of content before the first header' in capsys.readouterr().out

    def test_stream_remove_verbose_reports_count(self, leading_file, capsys):
        list(protfasta.read_fasta_stream(leading_file, leading_content_action='remove', verbose=True))
        assert 'Removed 2 lines of content before the first header' in capsys.readouterr().out

    @pytest.mark.parametrize('action', ['fail', 'remove'])
    def test_blank_lines_before_first_header_are_not_content(self, tmp_path, action):
        f = tmp_path / 'blank_lead.fasta'
        f.write_text('\n   \n\t\n>a\nACD\n')
        assert protfasta.read_fasta(str(f), leading_content_action=action) == {'a': 'ACD'}
        assert list(protfasta.read_fasta_stream(str(f), leading_content_action=action)) == [('a', 'ACD')]

    @pytest.mark.parametrize('action', ['fail', 'remove'])
    def test_empty_file_gives_no_records(self, tmp_path, action):
        f = tmp_path / 'empty.fasta'
        f.write_text('')
        assert protfasta.read_fasta(str(f), leading_content_action=action) == {}
        assert list(protfasta.read_fasta_stream(str(f), leading_content_action=action)) == []

    def test_leading_bom_is_still_not_content(self, tmp_path):
        f = tmp_path / 'bom.fasta'
        f.write_bytes(b'\xef\xbb\xbf>a\nACD\n')
        assert protfasta.read_fasta(str(f)) == {'a': 'ACD'}

    def test_files_without_leading_content_unaffected(self):
        assert protfasta.read_fasta(SIMPLE_FILE) == protfasta.read_fasta(SIMPLE_FILE, leading_content_action='remove')

    @pytest.mark.parametrize('bad_action', ['ignore', 'skip', 'FAIL', None, ''])
    def test_invalid_action_rejected(self, leading_file, bad_action):
        with pytest.raises(ProtfastaException, match='leading_content_action'):
            protfasta.read_fasta(leading_file, leading_content_action=bad_action)
        with pytest.raises(ProtfastaException, match='leading_content_action'):
            protfasta.read_fasta_stream(leading_file, leading_content_action=bad_action)

    def test_failure_does_not_touch_output_file(self, leading_file, tmp_path):
        # neither reader may create, truncate or write to the output when the
        # input turns out to have content before its first header
        outfile = tmp_path / 'out.fasta'
        precious = b'>precious\nWWWW\n'
        outfile.write_bytes(precious)
        with pytest.raises(ProtfastaException, match='before the first header'):
            protfasta.read_fasta(leading_file, output_filename=str(outfile))
        with pytest.raises(ProtfastaException, match='before the first header'):
            list(protfasta.read_fasta_stream(leading_file, output_filename=str(outfile)))
        assert outfile.read_bytes() == precious

    def test_remove_with_output_filename_round_trips(self, leading_file, tmp_path):
        outfile = tmp_path / 'out.fasta'
        protfasta.read_fasta(leading_file, leading_content_action='remove', output_filename=str(outfile))
        assert protfasta.read_fasta(str(outfile), return_list=True) == self.RECORDS


# ---------------------------------------------------------------------------
# TestAsciiOnlyUpperCasing
# ---------------------------------------------------------------------------
class TestAsciiOnlyUpperCasing:
    """Only a-z are upper-cased when a sequence is read.

    str.upper() applies the full Unicode case mapping, which turns some
    non-ASCII characters into valid residues (and can change the length
    of the sequence), so they used to pass default validation.
    """

    # characters that str.upper() maps onto one or more valid residues
    CASE_MAPPED_TO_RESIDUES = ['\u00df', '\u017f', '\u0131', '\ufb01']

    def _write(self, tmp_path, sequence):
        f = tmp_path / 'unicode.fasta'
        f.write_text('>a\n%s\n' % sequence, encoding='utf-8')
        return str(f)

    def test_ascii_lower_case_still_upper_cased(self, tmp_path):
        f = self._write(tmp_path, 'acdEfg')
        assert protfasta.read_fasta(f) == {'a': 'ACDEFG'}
        assert list(protfasta.read_fasta_stream(f)) == [('a', 'ACDEFG')]

    @pytest.mark.parametrize('character', CASE_MAPPED_TO_RESIDUES)
    def test_non_ascii_character_is_an_invalid_residue(self, tmp_path, character):
        f = self._write(tmp_path, 'AC' + character + 'D')
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(f)
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            list(protfasta.read_fasta_stream(f))

    @pytest.mark.parametrize('character', CASE_MAPPED_TO_RESIDUES)
    def test_non_ascii_character_survives_unchanged(self, tmp_path, character):
        # the ASCII letters around it are still upper-cased, and the length
        # of the sequence does not change
        f = self._write(tmp_path, 'ac' + character + 'd')
        expected = 'AC' + character + 'D'
        assert protfasta.read_fasta(f, invalid_sequence_action='ignore') == {'a': expected}
        assert list(protfasta.read_fasta_stream(f, invalid_sequence_action='ignore')) == [('a', expected)]

    def test_helper(self):
        assert _io._upper_case_sequence('acd') == 'ACD'
        assert _io._upper_case_sequence('ac\u00dfd') == 'AC\u00dfD'


# ---------------------------------------------------------------------------
# TestSequencesEmptiedByConversion
# ---------------------------------------------------------------------------
class TestSequencesEmptiedByConversion:
    """A sequence made only of characters the conversion table deletes.

    Conversion used to hand such a record back with an empty sequence
    whatever empty_sequence_action said.
    """

    CONTENT = '>a\n***\n>b\nACD\n'

    @pytest.fixture
    def stars_file(self, tmp_path):
        f = tmp_path / 'stars.fasta'
        f.write_text(self.CONTENT)
        return str(f)

    @pytest.mark.parametrize('action', ['convert', 'convert-ignore', 'convert-remove'])
    def test_fails_by_default(self, stars_file, action):
        with pytest.raises(ProtfastaException, match='left no sequence at all for header \\(a\\)'):
            protfasta.read_fasta(stars_file, invalid_sequence_action=action)
        with pytest.raises(ProtfastaException, match='left no sequence at all for header \\(a\\)'):
            list(protfasta.read_fasta_stream(stars_file, invalid_sequence_action=action))

    @pytest.mark.parametrize('action', ['convert', 'convert-ignore', 'convert-remove'])
    def test_remove(self, stars_file, action):
        kwargs = {'invalid_sequence_action': action, 'empty_sequence_action': 'remove', 'return_list': True}
        assert protfasta.read_fasta(stars_file, **kwargs) == [['b', 'ACD']]
        assert list(protfasta.read_fasta_stream(stars_file, **kwargs)) == [['b', 'ACD']]

    def test_ignore_keeps_the_empty_record(self, stars_file):
        kwargs = {'invalid_sequence_action': 'convert', 'empty_sequence_action': 'ignore', 'return_list': True}
        assert protfasta.read_fasta(stars_file, **kwargs) == [['a', ''], ['b', 'ACD']]
        assert list(protfasta.read_fasta_stream(stars_file, **kwargs)) == [['a', ''], ['b', 'ACD']]

    def test_remove_verbose_reports_count(self, stars_file, capsys):
        protfasta.read_fasta(stars_file, invalid_sequence_action='convert', empty_sequence_action='remove', verbose=True)
        assert 'Removed 1 of 2 records left with no sequence after conversion' in capsys.readouterr().out

    def test_stream_does_not_write_the_empty_record(self, stars_file, tmp_path):
        outfile = tmp_path / 'out.fasta'
        list(protfasta.read_fasta_stream(stars_file, invalid_sequence_action='convert',
                                         empty_sequence_action='remove', output_filename=str(outfile)))
        assert protfasta.read_fasta(str(outfile)) == {'b': 'ACD'}

    def test_without_conversion_nothing_changes(self, stars_file):
        # '***' is simply invalid when nothing is being converted
        with pytest.raises(ProtfastaException, match='invalid amino acid'):
            protfasta.read_fasta(stars_file)


# ---------------------------------------------------------------------------
# TestStreamOutputValidation
# ---------------------------------------------------------------------------
class TestStreamOutputValidation:
    """read_fasta_stream(output_filename=...) applies write_fasta's checks.

    The tee used to format records straight to disk, so it could write a
    file that write_fasta would have refused and that did not read back
    as the records that were yielded.
    """

    def test_header_with_line_break_refused_by_both_readers(self, tmp_path):
        f = tmp_path / 'in.fasta'
        f.write_text('>a|b\nACD\n>c|d\nEFG\n')
        outfile = tmp_path / 'out.fasta'

        def break_header(header):
            return header.replace('|', '\n>')

        with pytest.raises(ProtfastaException, match='contains a line break'):
            protfasta.read_fasta(str(f), header_parser=break_header, output_filename=str(outfile))
        with pytest.raises(ProtfastaException, match='contains a line break'):
            list(protfasta.read_fasta_stream(str(f), header_parser=break_header, output_filename=str(outfile)))

    def test_unvalidated_sequence_that_would_split_refused_by_both_readers(self, tmp_path):
        # with 60 residues per line the '>' lands at the start of line two
        f = tmp_path / 'in.fasta'
        f.write_text('>h\n' + 'A' * 60 + '>' + 'C' * 70 + '\n')
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match="would start with '>'"):
            protfasta.read_fasta(str(f), invalid_sequence_action='ignore', output_filename=str(outfile))
        with pytest.raises(ProtfastaException, match="would start with '>'"):
            list(protfasta.read_fasta_stream(str(f), invalid_sequence_action='ignore', output_filename=str(outfile)))

    def test_clean_stream_output_matches_write_fasta(self, tmp_path):
        streamed = tmp_path / 'streamed.fasta'
        written = tmp_path / 'written.fasta'
        records = list(protfasta.read_fasta_stream(SIMPLE_FILE, return_list=True, output_filename=str(streamed)))
        protfasta.write_fasta(records, str(written))
        assert streamed.read_bytes() == written.read_bytes()


# ---------------------------------------------------------------------------
# TestWriteFastaRoundTripGuards
# ---------------------------------------------------------------------------
class TestWriteFastaRoundTripGuards:
    """write_fasta refuses anything that would not read back unchanged,
    and reports every problem as a ProtfastaException."""

    def test_gt_at_start_of_wrapped_line_refused(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match="would start with '>'"):
            protfasta.write_fasta([['h', 'A' * 60 + '>' + 'C' * 10]], str(outfile))
        assert not outfile.exists()

    def test_gt_inside_a_line_round_trips(self, tmp_path):
        # the same sequence is fine when the '>' does not start a line
        outfile = tmp_path / 'out.fasta'
        seq = 'A' * 60 + '>' + 'C' * 10
        protfasta.write_fasta([['h', seq]], str(outfile), linelength=None)
        assert protfasta.read_fasta(str(outfile), invalid_sequence_action='ignore') == {'h': seq}

    def test_whitespace_at_end_of_wrapped_line_refused(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='would end in whitespace'):
            protfasta.write_fasta([['h', 'A' * 59 + ' ' + 'CCC']], str(outfile))
        assert not outfile.exists()

    def test_trailing_whitespace_refused(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='would end in whitespace'):
            protfasta.write_fasta([['h', 'ACD  ']], str(outfile))
        assert not outfile.exists()

    def test_interior_whitespace_round_trips(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta([['h', 'AC D']], str(outfile))
        assert protfasta.read_fasta(str(outfile), invalid_sequence_action='ignore') == {'h': 'AC D'}

    def test_gapped_sequence_unaffected(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        seq = 'A-C' * 50
        protfasta.write_fasta([['h', seq]], str(outfile))
        assert protfasta.read_fasta(str(outfile), alignment=True) == {'h': seq}

    @pytest.mark.parametrize('bad_filename', [None, 1, 3.5, 'null\0byte.fasta'])
    def test_bad_filename_raises_protfasta_exception(self, bad_filename):
        with pytest.raises(ProtfastaException, match="keyword 'filename'|Unable to open file for writing"):
            protfasta.write_fasta({'a': 'ACD'}, bad_filename)

    def test_null_byte_in_paths_raises_protfasta_exception(self, tmp_path):
        f = tmp_path / 'in.fasta'
        f.write_text('>a\nACD\n')
        with pytest.raises(ProtfastaException, match='Unable to read file'):
            protfasta.read_fasta('null\0byte.fasta')
        with pytest.raises(ProtfastaException, match='Unable to find file'):
            protfasta.read_fasta_stream('null\0byte.fasta')
        with pytest.raises(ProtfastaException, match='Unable to open file for writing'):
            protfasta.read_fasta(str(f), output_filename='null\0byte.fasta')
        with pytest.raises(ProtfastaException, match='Unable to open file for writing'):
            list(protfasta.read_fasta_stream(str(f), output_filename='null\0byte.fasta'))

    @pytest.mark.parametrize('bad_linelength', [float('inf'), float('nan'), True, 7.9])
    def test_bad_linelength_raises_protfasta_exception(self, tmp_path, bad_linelength):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='linelength'):
            protfasta.write_fasta({'a': 'ACD'}, str(outfile), linelength=bad_linelength)
        assert not outfile.exists()

    def test_whole_number_float_linelength_accepted(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta({'a': 'A' * 20}, str(outfile), linelength=10.0)
        assert outfile.read_text() == '>a\n' + 'A' * 10 + '\n' + 'A' * 10 + '\n\n'

    @pytest.mark.parametrize('record', [['a\ud800', 'ACD'], ['a', 'AC\ud800D']])
    def test_unencodable_record_does_not_truncate_existing_file(self, tmp_path, record):
        outfile = tmp_path / 'out.fasta'
        precious = b'>precious\nWWWW\n'
        outfile.write_bytes(precious)
        with pytest.raises(ProtfastaException, match='cannot be written as UTF-8'):
            protfasta.write_fasta([['ok', 'ACD'], record], str(outfile))
        assert outfile.read_bytes() == precious

    def test_escaped_byte_from_a_file_is_still_writable(self, tmp_path):
        # '\udce9' is how a stray 0xE9 byte read from a file is carried
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta([['caf\udce9', 'ACD']], str(outfile))
        assert outfile.read_bytes() == b'>caf\xe9\nACD\n\n'


# ---------------------------------------------------------------------------
# TestDictionaryOverwriteWarning
# ---------------------------------------------------------------------------
class TestDictionaryOverwriteWarning:
    """Records lost to a shared header in a dictionary return are reported."""

    @pytest.fixture
    def shared_header_file(self, tmp_path):
        f = tmp_path / 'shared.fasta'
        f.write_text('>a\nACD\n>a\nEFG\n>b\nHIK\n')
        return str(f)

    def test_dictionary_return_warns_with_the_count(self, shared_header_file):
        with pytest.warns(UserWarning, match='1 of 3 records share a header'):
            result = protfasta.read_fasta(shared_header_file, expect_unique_header=False)
        assert result == {'a': 'EFG', 'b': 'HIK'}

    def test_list_return_does_not_warn(self, shared_header_file):
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            result = protfasta.read_fasta(shared_header_file, expect_unique_header=False, return_list=True)
        assert result == [['a', 'ACD'], ['a', 'EFG'], ['b', 'HIK']]

    def test_unique_headers_do_not_warn(self):
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            protfasta.read_fasta(SIMPLE_FILE, expect_unique_header=False)


# ---------------------------------------------------------------------------
# TestCorrectionDictionaryWithAlignment
# ---------------------------------------------------------------------------
class TestCorrectionDictionaryWithAlignment:
    """alignment=True preserves '-', so a dictionary that converts it is refused."""

    @pytest.fixture
    def gapped_file(self, tmp_path):
        f = tmp_path / 'gapped.fasta'
        f.write_text('>a\nA-C-B\n')
        return str(f)

    @pytest.mark.parametrize('dictionary', [{'-': ''}, {'B': 'N', '-': 'G'}, {'--': '-'}])
    def test_gap_converting_dictionary_refused(self, gapped_file, dictionary):
        kwargs = {'alignment': True, 'invalid_sequence_action': 'convert', 'correction_dictionary': dictionary}
        with pytest.raises(ProtfastaException, match="alignment=True"):
            protfasta.read_fasta(gapped_file, **kwargs)
        with pytest.raises(ProtfastaException, match="alignment=True"):
            protfasta.read_fasta_stream(gapped_file, **kwargs)

    def test_other_dictionaries_allowed_and_gaps_preserved(self, gapped_file):
        result = protfasta.read_fasta(gapped_file, alignment=True, invalid_sequence_action='convert',
                                      correction_dictionary={'B': 'N'})
        assert result == {'a': 'A-C-N'}

    def test_gap_converting_dictionary_allowed_without_alignment(self, gapped_file):
        result = protfasta.read_fasta(gapped_file, invalid_sequence_action='convert',
                                      correction_dictionary={'-': '', 'B': 'N'})
        assert result == {'a': 'ACN'}


# ---------------------------------------------------------------------------
# TestErrorMessageDetails
# ---------------------------------------------------------------------------
class TestErrorMessageDetails:
    """An invalid character that cannot be seen is shown as its escape."""

    @pytest.mark.parametrize('character, shown', [('\t', "'\\t'"), (' ', "' '"), ('\x00', "'\\x00'"), ('*', '*')])
    def test_describe_character(self, character, shown):
        assert _utilities._describe_character(character) == shown

    def test_invisible_invalid_residue_is_visible_in_the_message(self, tmp_path):
        f = tmp_path / 'tab.fasta'
        f.write_text('>a\nAC\tD\n')
        with pytest.raises(ProtfastaException) as excinfo:
            protfasta.read_fasta(str(f))
        assert "invalid amino acid: '\\t'" in str(excinfo.value)
        with pytest.raises(ProtfastaException) as excinfo:
            list(protfasta.read_fasta_stream(str(f)))
        assert "invalid amino acid: '\\t'" in str(excinfo.value)


# ---------------------------------------------------------------------------
# TestStreamKeywordChecks
# ---------------------------------------------------------------------------
class TestStreamKeywordChecks:
    """silence_warnings and the end-of-stream verbose summary."""

    def test_memory_warning_emitted_when_a_growing_check_is_on(self):
        with pytest.warns(UserWarning, match='expect_unique_header=True'):
            list(protfasta.read_fasta_stream(SIMPLE_FILE, expect_unique_header=True))

    def test_silence_warnings_suppresses_that_warning(self):
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            list(protfasta.read_fasta_stream(SIMPLE_FILE, expect_unique_header=True, silence_warnings=True))

    @pytest.mark.parametrize('bad_value', ['no', 0, None])
    def test_silence_warnings_must_be_a_boolean(self, bad_value):
        with pytest.raises(ProtfastaException, match='silence_warnings'):
            protfasta.read_fasta_stream(SIMPLE_FILE, silence_warnings=bad_value)

    def test_verbose_summary_reports_what_was_streamed(self, capsys):
        list(protfasta.read_fasta_stream(SIMPLE_FILE, verbose=True))
        assert 'Streamed 9 of 9 records' in capsys.readouterr().out


# ---------------------------------------------------------------------------
# TestVerboseOutput
# ---------------------------------------------------------------------------
class TestVerboseOutput:
    """verbose=True reports what each step did; without it nothing is printed.

    One file exercises every step, with a different count for each so that
    a counter wired to the wrong message cannot go unnoticed.
    """

    # a      kept
    # a      duplicate record (same header and sequence as the first)
    # b      duplicate sequence (same sequence as a, different header)
    # c      invalid and not convertible ('#')
    # d      convertible (B -> N)
    # e      emptied by conversion ('***' -> '')
    # f      a header with no sequence
    # g      kept
    CONTENT = '>a\nACD\n>a\nACD\n>b\nACD\n>c\nAC#D\n>d\nACBD\n>e\n***\n>f\n>g\nEFG\n'
    OPTIONS = {
        'expect_unique_header': False,
        'duplicate_record_action': 'remove',
        'duplicate_sequence_action': 'remove',
        'invalid_sequence_action': 'convert-remove',
        'empty_sequence_action': 'remove',
        'return_list': True,
    }
    SURVIVORS = [['a', 'ACD'], ['d', 'ACND'], ['g', 'EFG']]

    @pytest.fixture
    def every_step_file(self, tmp_path):
        f = tmp_path / 'every_step.fasta'
        f.write_text(self.CONTENT)
        return str(f)

    def test_read_fasta_is_silent_by_default(self, capsys):
        protfasta.read_fasta(SIMPLE_FILE)
        assert capsys.readouterr().out == ''

    def test_stream_is_silent_by_default(self, capsys):
        list(protfasta.read_fasta_stream(SIMPLE_FILE))
        assert capsys.readouterr().out == ''

    def test_removing_without_verbose_is_silent(self, every_step_file, capsys):
        assert protfasta.read_fasta(every_step_file, **self.OPTIONS) == self.SURVIVORS
        protfasta.read_fasta(SIMPLE_FILE, duplicate_record_action='remove')
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            assert list(protfasta.read_fasta_stream(every_step_file, **self.OPTIONS)) == self.SURVIVORS
        assert capsys.readouterr().out == ''

    def test_read_fasta_reports_each_step(self, every_step_file, capsys):
        assert protfasta.read_fasta(every_step_file, verbose=True, **self.OPTIONS) == self.SURVIVORS
        out = capsys.readouterr().out
        # each step reports against the number of records that reached it
        assert 'Removed 1 records with no sequence' in out
        assert 'Parsed file to recover 7 sequences' in out
        assert 'Removed 1 of 7 due to duplicate records' in out
        assert 'Removed 1 of 6 due to duplicate sequences' in out
        assert 'Converted invalid residues in 2 sequences' in out
        assert 'Removed 1 of 5 due to sequences with invalid characters' in out
        assert 'Removed 1 of 4 records left with no sequence after conversion' in out

    def test_stream_reports_each_step(self, every_step_file, capsys):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            records = list(protfasta.read_fasta_stream(every_step_file, verbose=True, **self.OPTIONS))
        assert records == self.SURVIVORS
        out = capsys.readouterr().out
        # the stream reports everything against the number of records read
        assert 'Streaming file %s' % every_step_file in out
        assert 'Removed 2 of 8 records with no sequence' in out
        assert 'Removed 1 of 8 due to duplicate records' in out
        assert 'Removed 1 of 8 due to duplicate sequences' in out
        assert 'Converted invalid residues in 2 sequences' in out
        assert 'Removed 1 of 8 due to sequences with invalid characters' in out
        assert 'Streamed 3 of 8 records from %s' % every_step_file in out

    def test_stream_counts_sequences_removed_as_invalid(self, capsys):
        # plain 'remove' (no conversion first) keeps its own count
        assert list(protfasta.read_fasta_stream(BADCHAR_FILE, invalid_sequence_action='remove', verbose=True)) == []
        out = capsys.readouterr().out
        assert 'Removed 4 of 4 due to sequences with invalid characters' in out
        assert 'Streamed 0 of 4 records' in out

    def test_a_conversion_that_changes_nothing_is_not_counted(self, tmp_path, capsys):
        # 'A' -> 'A' rewrites the sequence without altering it
        f = tmp_path / 'no_op.fasta'
        f.write_text('>a\nACD\n>b\nEFG\n')
        options = {'invalid_sequence_action': 'convert-ignore', 'correction_dictionary': {'A': 'A'}, 'verbose': True}
        protfasta.read_fasta(str(f), **options)
        assert 'Converted invalid residues in 0 sequences' in capsys.readouterr().out
        list(protfasta.read_fasta_stream(str(f), **options))
        assert 'Converted invalid residues in 0 sequences' in capsys.readouterr().out

    def test_nothing_is_reported_removed_when_nothing_was_asked_for(self, capsys):
        protfasta.read_fasta(SIMPLE_FILE, verbose=True)
        list(protfasta.read_fasta_stream(SIMPLE_FILE, verbose=True))
        out = capsys.readouterr().out
        assert 'Removed' not in out
        assert 'Converted' not in out

    def test_unique_headers_make_the_record_step_a_reported_no_op(self, capsys):
        protfasta.read_fasta(SIMPLE_FILE, duplicate_record_action='remove', verbose=True)
        assert 'Removed 0 of 9 due to duplicate records (headers are unique)' in capsys.readouterr().out

    def test_dictionary_conversion_counts_overwrites(self, capsys):
        raw = [['a', 'ACD'], ['a', 'EFG'], ['a', 'HIK'], ['b', 'LMN']]
        assert _utilities.convert_list_to_dictionary(raw, verbose=True) == {'a': 'HIK', 'b': 'LMN'}
        out = capsys.readouterr().out
        assert 'Overwriting entry [count = 1]' in out
        assert 'Overwriting entry [count = 2]' in out
        assert 'count = 3' not in out
        assert 'return_list=True' in out
        assert 'uniquely added' not in out

    def test_dictionary_conversion_reports_a_single_overwrite(self, capsys):
        _utilities.convert_list_to_dictionary([['a', 'ACD'], ['a', 'EFG']], verbose=True)
        out = capsys.readouterr().out
        assert 'Overwriting entry [count = 1]' in out
        assert 'return_list=True' in out

    def test_dictionary_conversion_reports_no_overwrites(self, capsys):
        _utilities.convert_list_to_dictionary([['a', 'ACD'], ['b', 'EFG']], verbose=True)
        out = capsys.readouterr().out
        assert 'Overwriting' not in out
        assert 'uniquely added' in out


# ---------------------------------------------------------------------------
# TestDuplicateRecordsVersusSequences
# ---------------------------------------------------------------------------
class TestDuplicateRecordsVersusSequences:
    """A duplicate *record* shares header and sequence; a shared sequence
    under two headers is not one."""

    SAME_SEQUENCE = [['h1', 'ACD'], ['h2', 'ACD']]
    SAME_HEADER = [['h', 'ACD'], ['h', 'EFG']]

    def test_shared_sequence_is_not_a_duplicate_record(self):
        _utilities.fail_on_duplicates(self.SAME_SEQUENCE)
        assert _utilities.remove_duplicates(self.SAME_SEQUENCE) == self.SAME_SEQUENCE

    def test_shared_header_is_not_a_duplicate_record(self):
        _utilities.fail_on_duplicates(self.SAME_HEADER)
        assert _utilities.remove_duplicates(self.SAME_HEADER) == self.SAME_HEADER

    def test_shared_header_is_not_a_duplicate_sequence(self):
        _utilities.fail_on_duplicate_sequences(self.SAME_HEADER)
        assert _utilities.remove_duplicate_sequences(self.SAME_HEADER) == self.SAME_HEADER

    def test_stream_keeps_duplicate_records_by_default(self):
        # the streaming defaults check nothing that needs memory, so a file
        # with repeated records comes back whole
        streamed = list(protfasta.read_fasta_stream(DUPLICATE_RECORD_FILE, return_list=True))
        assert len(streamed) == 3
        assert streamed == protfasta.read_fasta(DUPLICATE_RECORD_FILE, expect_unique_header=False,
                                                duplicate_record_action='ignore', return_list=True)

    def test_stream_keeps_shared_sequences_when_removing_duplicate_records(self):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            streamed = list(protfasta.read_fasta_stream(DUPLICATE_SEQ_FILE, duplicate_record_action='remove'))
        assert len(streamed) == 3


# ---------------------------------------------------------------------------
# TestWriteFastaLineLengthBoundaries
# ---------------------------------------------------------------------------
class TestWriteFastaLineLengthBoundaries:
    """linelength at the edges of its clamping rules, checked line by line."""

    SEQUENCE = 'ACDEFGHIKLMNPQRSTVWY' * 2   # 40 residues

    @pytest.mark.parametrize('linelength, expected_width', [(1, 5), (4, 5), (5, 5), (6, 6), (7, 7), (39, 39), (40, 40), (41, 40)])
    def test_width_of_written_lines(self, tmp_path, linelength, expected_width):
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta({'h': self.SEQUENCE}, str(outfile), linelength=linelength)
        lines = outfile.read_text().split('\n')
        assert lines[0] == '>h'
        sequence_lines = [line for line in lines[1:] if line]
        assert ''.join(sequence_lines) == self.SEQUENCE
        # every line is full except possibly the last
        assert [len(line) for line in sequence_lines[:-1]] == [expected_width] * (len(sequence_lines) - 1)
        assert len(sequence_lines[0]) == expected_width
        assert len(sequence_lines[-1]) <= expected_width

    @pytest.mark.parametrize('linelength', [0, -1, None, False])
    def test_single_line(self, tmp_path, linelength):
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta({'h': self.SEQUENCE}, str(outfile), linelength=linelength)
        assert outfile.read_text() == '>h\n' + self.SEQUENCE + '\n\n'

    def test_single_line_starting_with_gt_refused(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match="would start with '>'"):
            protfasta.write_fasta([['h', '>ACD']], str(outfile), linelength=None)
        # a '>' anywhere else on the single line is fine
        protfasta.write_fasta([['h', 'A>CD']], str(outfile), linelength=None)
        assert outfile.read_text() == '>h\nA>CD\n\n'

    def test_single_line_ending_in_whitespace_refused(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match='would end in whitespace'):
            protfasta.write_fasta([['h', 'ACD ']], str(outfile), linelength=None)
        # whitespace one character in from the end is fine
        protfasta.write_fasta([['h', 'AC D']], str(outfile), linelength=None)
        assert outfile.read_text() == '>h\nAC D\n\n'

    def test_whitespace_just_inside_a_wrapped_line_is_fine(self, tmp_path):
        # the space is the second-to-last character of line one, not the last
        outfile = tmp_path / 'out.fasta'
        seq = 'A' * 8 + ' ' + 'C' * 6
        protfasta.write_fasta([['h', seq]], str(outfile), linelength=10)
        assert outfile.read_text() == '>h\n' + 'A' * 8 + ' C\n' + 'C' * 5 + '\n\n'


# ---------------------------------------------------------------------------
# TestRemainingEdgeCases
# ---------------------------------------------------------------------------
class TestRemainingEdgeCases:
    """Behaviours that nothing else pinned down (each one was found by
    breaking the code on purpose and seeing the suite still pass)."""

    def test_append_to_a_file_that_does_not_exist_yet(self, tmp_path):
        outfile = tmp_path / 'new.fasta'
        protfasta.write_fasta({'a': 'ACD'}, str(outfile), append_to_fasta=True)
        assert outfile.read_bytes() == b'>a\nACD\n\n'

    def test_append_to_an_empty_file(self, tmp_path):
        outfile = tmp_path / 'empty.fasta'
        outfile.write_bytes(b'')
        protfasta.write_fasta({'a': 'ACD'}, str(outfile), append_to_fasta=True)
        assert outfile.read_bytes() == b'>a\nACD\n\n'

    def test_append_to_a_one_byte_file(self, tmp_path):
        # a single character with no line break still needs one before the
        # appended header
        outfile = tmp_path / 'one.fasta'
        outfile.write_bytes(b'X')
        protfasta.write_fasta({'a': 'ACD'}, str(outfile), append_to_fasta=True)
        assert outfile.read_bytes() == b'X\n>a\nACD\n\n'

    def test_stream_output_replaces_an_existing_file(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        outfile.write_text('>stale\nWWWW\n\n')
        list(protfasta.read_fasta_stream(SIMPLE_FILE, output_filename=str(outfile)))
        assert protfasta.read_fasta(str(outfile)) == protfasta.read_fasta(SIMPLE_FILE)

    def test_read_fasta_output_replaces_an_existing_file(self, tmp_path):
        outfile = tmp_path / 'out.fasta'
        outfile.write_text('>stale\nWWWW\n\n')
        protfasta.read_fasta(SIMPLE_FILE, output_filename=str(outfile))
        assert protfasta.read_fasta(str(outfile)) == protfasta.read_fasta(SIMPLE_FILE)

    def test_leading_content_line_at_the_quoting_limit_is_shown_whole(self, tmp_path):
        f = tmp_path / 'limit.fasta'
        line = 'A' * _io._MAX_QUOTED_LINE_LENGTH
        f.write_text(line + '\n>a\nACD\n')
        with pytest.raises(ProtfastaException) as excinfo:
            protfasta.read_fasta(str(f))
        assert repr(line) + ')' in str(excinfo.value)
        assert '...' not in str(excinfo.value)

    def test_empty_record_messages_say_where_the_emptiness_came_from(self, tmp_path):
        from_file = tmp_path / 'from_file.fasta'
        from_file.write_text('>a\n>b\nACD\n')
        with pytest.raises(ProtfastaException) as excinfo:
            protfasta.read_fasta(str(from_file), invalid_sequence_action='convert')
        assert 'header with no sequence after it (a)' in str(excinfo.value)
        assert 'Converting' not in str(excinfo.value)

        from_conversion = tmp_path / 'from_conversion.fasta'
        from_conversion.write_text('>a\n***\n>b\nACD\n')
        with pytest.raises(ProtfastaException) as excinfo:
            protfasta.read_fasta(str(from_conversion), invalid_sequence_action='convert')
        assert 'Converting invalid residues left no sequence at all for header (a)' in str(excinfo.value)
        assert 'no sequence after it' not in str(excinfo.value)

    def test_header_parser_smoke_test_is_on_by_default(self):
        # works on every real header in the file, but not on the test string
        def needs_a_pipe(header):
            return header.split('|')[1]

        with pytest.raises(ProtfastaException, match='testing the header_parser function'):
            protfasta.read_fasta(SIMPLE_FILE, header_parser=needs_a_pipe)
        with pytest.raises(ProtfastaException, match='testing the header_parser function'):
            protfasta.read_fasta_stream(SIMPLE_FILE, header_parser=needs_a_pipe)

        result = protfasta.read_fasta(SIMPLE_FILE, header_parser=needs_a_pipe, check_header_parser=False)
        assert 'O00401' in result
        assert len(result) == 9
        streamed = list(protfasta.read_fasta_stream(SIMPLE_FILE, header_parser=needs_a_pipe, check_header_parser=False))
        assert [header for header, _ in streamed] == list(result)

    def test_workflow_step_rejects_an_unknown_action(self):
        from protfasta import protfasta as _workflow
        with pytest.raises(ProtfastaException, match='invalid_sequence_action'):
            _workflow._deal_with_invalid_sequences([['a', 'ACD']], 'no-such-action')


# ---------------------------------------------------------------------------
# TestInputOutputFailures
# ---------------------------------------------------------------------------
class FullDisk(io.RawIOBase):
    """A file on a disk with no space left: it opens, but nothing can be written."""

    def writable(self):
        return True

    def write(self, data):
        raise OSError(errno.ENOSPC, 'No space left on device')


class StallingFile(io.StringIO):
    """A file that gives up its first line and then stops responding."""

    def __next__(self):
        if self.tell() > 0:
            raise OSError(errno.ETIMEDOUT, 'Operation timed out')
        return super().__next__()


class TestInputOutputFailures:
    """A file that fails *after* it was opened is a ProtfastaException too.

    Only failures to open a file used to be converted, so a full disk or a
    network file that stopped responding raised a raw OSError.
    """

    # one record small enough to sit in the write buffer until the file is
    # closed, and one big enough to be written out part-way through
    SMALL = {'a': 'ACD'}
    LARGE = {'a': 'ACDEFGHIKL' * 300_000}

    @pytest.fixture
    def full_disk(self, monkeypatch):
        def open_on_full_disk(filename, append=False):
            return io.TextIOWrapper(io.BufferedWriter(FullDisk()), encoding='utf-8')

        monkeypatch.setattr(_io, '_open_output', open_on_full_disk)

    @pytest.fixture
    def stalling_input(self, monkeypatch):
        monkeypatch.setattr(_io, '_open_fasta', lambda filename: StallingFile('>a\nACD\n>b\nEFG\n'))

    @pytest.mark.filterwarnings('ignore::pytest.PytestUnraisableExceptionWarning')
    @pytest.mark.parametrize('records', [SMALL, LARGE])
    def test_full_disk(self, tmp_path, full_disk, records):
        source = tmp_path / 'in.fasta'
        source.write_text('>a\n%s\n' % records['a'])

        with pytest.raises(ProtfastaException, match='Unable to finish writing file: out.fasta\n.*No space left'):
            protfasta.write_fasta(records, 'out.fasta')
        with pytest.raises(ProtfastaException, match='Unable to finish writing file: out.fasta\n.*No space left'):
            protfasta.read_fasta(source, output_filename='out.fasta')
        with pytest.raises(ProtfastaException, match=r'Unable to finish streaming file: .*\(writing to out.fasta\)\n.*No space left'):
            list(protfasta.read_fasta_stream(source, output_filename='out.fasta'))

    def test_read_that_fails_part_way(self, stalling_input):
        with pytest.raises(ProtfastaException, match='Unable to finish reading file: .*\n.*timed out'):
            protfasta.read_fasta(SIMPLE_FILE)
        with pytest.raises(ProtfastaException, match='Unable to finish streaming file: .*\n.*timed out'):
            list(protfasta.read_fasta_stream(SIMPLE_FILE))

    @pytest.mark.filterwarnings('ignore::pytest.PytestUnraisableExceptionWarning')
    def test_stream_closes_its_input_when_closing_the_output_fails(self, full_disk, monkeypatch):
        source = io.StringIO('>a\nACD\n')
        monkeypatch.setattr(_io, '_open_fasta', lambda filename: source)
        with pytest.raises(ProtfastaException, match='No space left'):
            list(protfasta.read_fasta_stream(SIMPLE_FILE, output_filename='out.fasta'))
        assert source.closed

    def test_abandoned_stream_closes_both_files(self, tmp_path, monkeypatch):
        outfile = tmp_path / 'out.fasta'
        opened = []

        def remember(open_function):
            def open_and_remember(filename):
                opened.append(open_function(filename))
                return opened[-1]
            return open_and_remember

        monkeypatch.setattr(_io, '_open_fasta', remember(_io._open_fasta))
        monkeypatch.setattr(_io, '_open_output', remember(_io._open_output))
        stream = protfasta.read_fasta_stream(SIMPLE_FILE, output_filename=outfile)
        header, sequence = next(stream)
        stream.close()
        assert [handle.closed for handle in opened] == [True, True]
        assert protfasta.read_fasta(outfile) == {header: sequence}


# ---------------------------------------------------------------------------
# TestAppendToUnreadableFile
# ---------------------------------------------------------------------------
class TestAppendToUnreadableFile:
    """Appending to a file we may write to but not read.

    Its last byte cannot be checked, and assuming it was a line break glued
    the new header onto the last sequence, merging the two records.
    """

    @pytest.fixture
    def write_only_file(self, tmp_path):
        f = tmp_path / 'write_only.fasta'
        f.write_bytes(b'>a\nACD')
        f.chmod(0o200)
        if os.access(f, os.R_OK):
            pytest.skip('this user can read any file, whatever its permissions')
        yield f
        f.chmod(0o600)

    def test_records_are_not_merged(self, write_only_file):
        protfasta.write_fasta({'b': 'EFG'}, write_only_file, append_to_fasta=True)
        write_only_file.chmod(0o600)
        assert protfasta.read_fasta(write_only_file) == {'a': 'ACD', 'b': 'EFG'}


# ---------------------------------------------------------------------------
# TestPrintableMessages
# ---------------------------------------------------------------------------
class TestPrintableMessages:
    """Every message can be printed, whatever the filename or header holds.

    A stray non-UTF-8 byte in a filename or in a file's contents is carried
    as a lone surrogate, and printing one raises a UnicodeEncodeError.
    """

    UNDECODABLE_NAME = 'caf\udce9.fasta'

    def test_missing_file(self):
        for read in (protfasta.read_fasta, protfasta.read_fasta_stream):
            with pytest.raises(ProtfastaException, match='Unable to find file') as excinfo:
                read(self.UNDECODABLE_NAME)
            assert 'caf\\udce9.fasta' in str(excinfo.value)
            str(excinfo.value).encode('utf-8')

    def test_unwritable_file(self, tmp_path):
        with pytest.raises(ProtfastaException, match='Unable to open file for writing') as excinfo:
            protfasta.write_fasta({'a': 'ACD'}, tmp_path / 'missing' / self.UNDECODABLE_NAME)
        str(excinfo.value).encode('utf-8')

    def test_header_parser_error_that_quotes_the_header(self, tmp_path):
        def refuse(header):
            raise ValueError('cannot parse ' + header)

        f = tmp_path / 'latin1.fasta'
        f.write_bytes(b'>caf\xe9\nACD\n')
        with pytest.raises(ProtfastaException, match='cannot parse caf') as excinfo:
            protfasta.read_fasta(f, header_parser=refuse, check_header_parser=False)
        str(excinfo.value).encode('utf-8')


# ---------------------------------------------------------------------------
# TestLineLengthNumberTypes
# ---------------------------------------------------------------------------
class TestLineLengthNumberTypes:
    """A fractional linelength is refused whatever type of number it is.

    Only a Python float used to be checked, so Decimal('7.9') (or a
    numpy.float32) was quietly rounded down to 7.
    """

    @pytest.mark.parametrize('fractional', [7.9, Decimal('7.9'), Fraction(79, 10), Decimal('Infinity')])
    def test_fractional_number_refused(self, tmp_path, fractional):
        outfile = tmp_path / 'out.fasta'
        with pytest.raises(ProtfastaException, match="keyword 'linelength'"):
            protfasta.write_fasta({'a': 'ACD'}, outfile, linelength=fractional)
        assert not outfile.exists()

    @pytest.mark.parametrize('whole', [7, 7.0, '7', ' 7 ', Decimal('7'), Fraction(14, 2)])
    def test_whole_number_accepted(self, tmp_path, whole):
        outfile = tmp_path / 'out.fasta'
        protfasta.write_fasta({'a': 'ACDEFGHIK'}, outfile, linelength=whole)
        assert outfile.read_text() == '>a\nACDEFGH\nIK\n\n'


# ---------------------------------------------------------------------------
# TestCorrectionDictionaryCase
# ---------------------------------------------------------------------------
class TestCorrectionDictionaryCase:
    """correction_dictionary is upper-cased, because every sequence is.

    A lower-case key used to match nothing, and a lower-case value put an
    invalid residue into the sequence.
    """

    @pytest.fixture
    def mixed_case_file(self, tmp_path):
        f = tmp_path / 'mixed_case.fasta'
        f.write_text('>upper\nACXXB\n>lower\nacxxb\n')
        return f

    @staticmethod
    def _read_both_ways(filename, dictionary, action):
        """Read with both readers, check that they agree, and return the records."""
        options = {'invalid_sequence_action': action, 'correction_dictionary': dictionary, 'return_list': True}
        records = protfasta.read_fasta(filename, **options)
        assert list(protfasta.read_fasta_stream(filename, **options)) == records
        return records

    @pytest.mark.parametrize('action', ['convert', 'convert-ignore', 'convert-remove'])
    @pytest.mark.parametrize('dictionary', [
        {'X': 'G', 'B': 'N'},
        {'x': 'G', 'b': 'N'},
        {'X': 'g', 'B': 'n'},
        {'x': 'g', 'b': 'n'},
        {'X': 'G', 'x': 'g', 'B': 'N', 'b': 'N'},
    ])
    def test_case_makes_no_difference(self, mixed_case_file, dictionary, action):
        assert self._read_both_ways(mixed_case_file, dictionary, action) == [['upper', 'ACGGN'], ['lower', 'ACGGN']]

    def test_multi_character_key(self, mixed_case_file):
        records = self._read_both_ways(mixed_case_file, {'xX': 'g', 'b': ''}, 'convert')
        assert records == [['upper', 'ACG'], ['lower', 'ACG']]

    def test_contradictory_replacements_refused(self, mixed_case_file):
        options = {'invalid_sequence_action': 'convert', 'correction_dictionary': {'B': 'N', 'b': 'D'}}
        with pytest.raises(ProtfastaException, match="two different replacements for 'B'"):
            protfasta.read_fasta(mixed_case_file, **options)
        # an argument problem, so the stream reports it before iteration starts
        with pytest.raises(ProtfastaException, match="two different replacements for 'B'"):
            protfasta.read_fasta_stream(mixed_case_file, **options)

    def test_non_ascii_characters_are_left_alone(self, tmp_path):
        # str.upper() would turn the key into 'SS', which is valid sequence
        f = tmp_path / 'eszett.fasta'
        f.write_text('>a\nSS\u00dfC\n', encoding='utf-8')
        assert self._read_both_ways(f, {'\u00df': 'a'}, 'convert') == [['a', 'SSAC']]

    def test_callers_dictionary_is_not_modified(self, mixed_case_file):
        dictionary = {'x': 'g', 'b': 'n'}
        self._read_both_ways(mixed_case_file, dictionary, 'convert')
        assert dictionary == {'x': 'g', 'b': 'n'}
