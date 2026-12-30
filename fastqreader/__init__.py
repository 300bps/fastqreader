# FASTQ File Reader
# By: David Smith / Brett Smith
# Date: 12/26/2026
# License: MIT
"""
This package enables reading and parsing data from a Fastq file. The fastq file may be a simple text file, a gzipped
Fastq file, or a zipped Fastq file. The extension(s) of the file indicate the contents and any optional compression.
Valid Fastq file extensions are '.fq' or '.fastq'. Valid compression file extensions are '.gz', '.gzip', or '.zip'.
See the examples below.

Begin by creating a FastqReader object for the desired valid Fastq file to be read. If the file can't be found or
has an invalid name/extension/type, a ValueError will be raised upon attempted creation of the FastqReader object.
Once a valid FastqReader object is created, it may be used to iterate over the Fastq records in the file. Examples
include simply using it in a for loop or manually iterating over it. The object performs minimal validation of the
Fastq format, but can be configured to throw a FastqRecordError exception for any record errors that are detected.

Because FastqReader implements the iterator/iterable protocols, it "lazily" reads each record as requested instead
of reading them all into memory at one time. This requires far less memory than reading entire Fastq files at one time.
FastqReader supports the context manager protocol and can be used in 'with' blocks.


Filetype / filename examples:
-----------------------------
    Uncompressed text file: file.fq, file.fastq
    Gzip-compressed file: file.fq.gz, file.fq.gzip, file.fastq.gz, file.fastq.gzip
    Zip-compressed file: file.zip, file.fq.zip, file.fastq.zip


Simple usage example 1:
-----------------------
from fastqreader import FastqReader
import time

try:
    # Create in a try/except block to catch any ValueError exceptions that may occur due to invalid file/filename
    fastq_file = "sample.fastq"
    fq_reader = FastqReader(fastq_file, raise_on_record_error=False)

except ValueError as err:
    # TODO: Handle errors while attempting to open the file here
    print("Error msg:", err)
    print("Error opening file. Check that the file exists and the name is valid.")
    sys.exit(-1)


# Use the FastqReader object in the for loop to read and work with each record
# (Note: enumerate can be used return the numeric index of each record)
start_time = time.time()
for i, r in enumerate(fq_reader, start=1):

    # TODO: Do work with records here

    # Example: way to stop reading/processing after the first 100 records
    if i > 100:
        break

    # Example: print every 3rd record
    if i % 3 == 0:
        print(f"Rec #{i:d}: {r}")

# Print final stats
end_time = time.time()
print("Number of records read: ", fq_reader.records_read)
print("Number of records with possible formatting errors: ", fq_reader.record_errors)
print(f"Total time: {end_time - start_time:.4f}")


Simple usage example 2:
-----------------------
from fastqreader import FastqReader, FastqRecordError, FastqRecord, FastqShortRecord
import sys
import time

print("Simple Usage Example 2 -- create a FastqRecord iterator and use it to read the sample FASTQ file.")
print()

# Create in a try/except block to catch any ValueError exceptions that may occur due to invalid file/filename
try:
    fastq_file = "sample.fastq"
    print(f"Creating FastqReader iterator for FASTQ file: '{fastq_file}'.")
    # Create the iterator to read the sample FASTQ file
    reader = FastqReader(fastq_file, raise_on_record_error=True)

except ValueError as err:
    # TODO: Handle errors while attempting to open the file here
    print("Error msg:", err)
    print("Error opening file. Check that the file exists and the name is valid.")
    sys.exit(-1)


# Context manager supported
with reader as fq_reader:
    # Starting timestamp
    start_time = time.time()

    # If FastqReader created w/ 'raise_on_record_error' True, use try/except block to catch any FastqRecordErrors
    try:
        # Read, return, and use each fastq record one-at-a-time
        record: FastqRecord
        for record_num, record in enumerate(fq_reader, start=1):
            # TODO: Do work with records here

            # As an example, simply print record data
            print()
            print(f"[Record {record_num:d}]")
            print("\t", record.header)
            print("\t", record.sequence)
            # Show accessing record.quality_header <-> record[2] as standard tuple using positional access
            print("\t", record[2])
            print("\t", record.quality)

    except FastqRecordError as err:
        # Do any record error handling here
        # (Simply printing the exception for this example)
        print(err)


# Print final stats
# Ending timestamp
end_time = time.time()
print()
print("Total number of records read: ", fq_reader.records_read)
print("Number of records with possible formatting errors: ", fq_reader.record_errors)
print(f"Total time: {1000*(end_time - start_time):.3f}ms")
"""

from collections import namedtuple
from collections.abc import Iterator
import gzip
from pathlib import Path
import zipfile

# __all__ used by 'from fastqreader import *' imports
__all__ = ["FastqReader", "FastqRecordError", "FastqRecord", "FastqShortRecord"]

# Configuration options
_INCLUDE_DEBUG_PRINTS = False       # True-Enable module debug prints for development; False-Silence debug output



# Namedtuple that stores data from a complete fastq "read"/record
FastqRecord = namedtuple("FastqRecord", ["header", "sequence", "quality_header", "quality"])
"""
FastqRecord: A namedtuple (also accessible as standard tuple (e.g. nt.header <-> nt[0])) storing a Fastq record.
    :param header: The sequence identifier (as-read) of the erroneous record.
    :param sequence: The raw sequence data (as-read) of the erroneous record.
    :param quality_header: The quality header separator line (the '+' line) (as-read) of the erroneous record.
    :param quality: The Phred quality scores (as-read) of the erroneous record.
"""



# Namedtuple that stores JUST the header and sequence info from a fastq "read"/record
FastqShortRecord = namedtuple("FastqShortRecord", ["header", "sequence"])
"""
FastqShortRecord: A namedtuple (also accessible as tuple (e.g. nt.header <-> nt[0])) storing an ABRIDGED Fastq record.
    :param header: The sequence identifier (as-read) of the erroneous record.
    :param sequence: The raw sequence data (as-read) of the erroneous record.
"""



class FastqReader(Iterator):
    """
    Fastq file reader iterable/iterator. Handles fastq files in the following formats as specified by extensions:
        (text file -- ex: file.fq, file.fastq), (zip file -- ex: file.zip, file.fq.zip, file.fastq.zip), and
        (gzip file -- ex: file.fq.gz, file.fq.gzip, file.fastq.gz, file.fastq.gzip)

    Public instance variables:
        .records_read   -   Count of the number of records read during iteration
        .record_errors  -   Count of the number of records with observed formatting errors
    """

    VALID_FILETYPE_EXTENSIONS = [".fq", ".fastq"]       # Filename must include one of these
    VALID_ZIP_EXTENSIONS = [".zip", ".gzip", ".gz"]     # Filename may optionally end with one of these


    def __init__(self, infile: [Path, str], raise_on_record_error: bool = False, return_shortrecords: bool = False):
        """
        :param infile: Str or Path of the fastq file to read.
        :param raise_on_record_error:
                    True - Raise FastqRecordError exception for records that fail formatting checks;
                    False - Ignore record formatting errors when possible
        :param return_shortrecords: True-Iterator returns FastqShortRecord; False-Iterator returns full FastqRecord
        """

        # Set public interface instance values
        self.records_read = 0                                   # Count total number of records read during iteration
        self.record_errors = 0                                  # Count number of records with formatting issues

        # Set instance default values
        self._infile = None
        self._is_open = False
        self._is_zipped = False
        self._zip_ext = ""
        self._zipfile = None                                    # Only populated if handle to a zipfile is needed
        self._raise_on_record_error = raise_on_record_error     # Specify record formatting error behavior
        self._return_shortrecords = return_shortrecords         # Specify iterator return-type
        self._current_file_handle = None                        # Current file-like object being used
        self._file_handles = []                                 # List of open file-like object handles to iterate over

        # If path specified as string, implicitly convert it the a Path object
        if isinstance(infile, str):
            infile = Path(infile)
        elif not isinstance(infile, Path):
            raise TypeError("'infile' must be a string or pathlib.Path.")

        # Test if infile exists and is valid - fail out if not
        valid, reason = self._is_infile_valid(infile)
        if not valid:
            self._debug_print(f"Invalid input file ({reason})")
            raise ValueError(reason)

        # Filename is good ...
        self._infile = infile

        # Attempt to open
        self._open()

        return


    def __iter__(self) -> Iterator:
        """
        (Iterator protocol)
        Initialize and return the iterator.
        :return: Iterator
        """
        if not self._is_open:
            self._open()

        # Initialize fh iterator and current file handle
        self._file_handles_iterator = iter(self._file_handles)
        try:
            self._current_file_handle = next(self._file_handles_iterator)
        except StopIteration:
            raise ValueError("Error initializing file iterator.")

        return self


    def __next__(self) -> [FastqRecord, FastqShortRecord]:
        """
        (Iterator protocol)
        Iterate returning the next record from the fastq file.
        :return: Return FastqShortRecord or FastqRecord determined by value of 'return_shortrecords' as object created.
        """

        def _readline_to_str(line: [bytes, str]) -> str:
            """
            Read/readline returns strings for files and gzip opened in text mode, but bytes for zipfile. Makes sure
            format is converted to str if bytes.
            :param line: a line read in as either str or bytes.
            :return: The input line as a string.
            """
            if isinstance(line, str):
                pass
            elif isinstance(line, (bytes, bytearray)):
                line = line.decode()
            else:
                raise TypeError("Data is neither bytes nor string.")
            return line

        try:
            # Attempt to read the 4 lines of the record (but don't rstrip until after check for EOF)
            header = _readline_to_str(self._current_file_handle.readline())
            sequence = _readline_to_str(self._current_file_handle.readline())
            quality_header = _readline_to_str(self._current_file_handle.readline())
            quality = _readline_to_str(self._current_file_handle.readline())

        except (zipfile.BadZipFile, zipfile.LargeZipFile, EOFError, OSError) as error:
            # Error occurred with zip/gzip format read, or other read-related error
            self._debug_print(f"Exception occurred during read iteration: {str(error)}.")

            # Raise exception on formatting error if requested to do so
            if self._raise_on_record_error:
                self.records_read += 1
                self.record_errors += 1
                err = FastqRecordError(self.records_read, "", "", "", "")
                raise err

            raise StopIteration()

        # Test for EOF
        is_eof = "" in (header, sequence, quality_header, quality)
        if is_eof:
            # EOF, so attempt to close file
            if self._current_file_handle and not self._current_file_handle.closed:
                self._debug_print(f"Closing source '{self._current_file_handle.name}'")
                self._current_file_handle.close()

            # Test to see if another file_handle to read
            try:
                self._current_file_handle = next(self._file_handles_iterator)

                # Since read was empty (EOF), and we just switched to a new filehandle, read values from it
                return next(self)

            except StopIteration:
                # Must explicitly close ZipFile if one was opened (.fp is None when closed; not None when open)
                if self._zipfile and self._zipfile.fp:
                    self._debug_print(f"Closing zipfile '{self._zipfile.filename}'")
                    self._zipfile.close()

                # If no more file handles available, end iteration
                raise

        # Basic protocol tests of record's data
        record_valid = True
        record_valid &= header.startswith("@")              # Header should start with @
        record_valid &= quality_header.startswith("+")      # 3rd line should start with quality_header


        # Track read stats
        self.records_read += 1
        if not record_valid:
            self.record_errors += 1

            self._debug_print(f"Error #{self.record_errors:d}: Record #{self.records_read:d}"
                              f" may have a formatting error.\n\t(Record header: {header.strip():s})")

            # Raise exception on formatting error if requested to do so
            if self._raise_on_record_error:
                err = FastqRecordError(self.records_read, header.rstrip("\n"), sequence.rstrip("\n"),
                                       quality_header.rstrip("\n"), quality.rstrip("\n"))
                raise err

        # Strip the \n from each line and return the requested named tuple
        if self._return_shortrecords:
            return FastqShortRecord(header.rstrip('\n'), sequence.rstrip('\n'))

        return FastqRecord(header.rstrip('\n'), sequence.rstrip('\n'), quality_header.rstrip('\n'), quality.rstrip('\n'))


    def __enter__(self):
        """
        (Context manager protocol)
        (Nothing to do here since file already opened on object creation.)
        :return: This iterator
        """

        self._debug_print("<Enter context manager>")

        return self


    def __exit__(self, exc_type, exc_val, exc_tb):
        """
        (Context manager protocol)
        When used in a 'with' context block, automatically closes all open file handles when exiting context block.
        Note: Params are ignored
        :return: False - bubble up any exceptions that may have occurred
        """
        # Attempt to close any open file handles
        for fhandle in self._file_handles:
            if fhandle and not fhandle.closed:
                self._debug_print(f"Closing source '{fhandle.name}'")
                fhandle.close()

        # If a ZipFile was opened, must track and close it explicitly (.fp is None when closed; not None when open)
        if self._zipfile and self._zipfile.fp:
            self._debug_print(f"Closing zipfile '{self._zipfile.filename}'")
            self._zipfile.close()

        self._debug_print("<Exit context manager>")

        return False


    def _open(self):
        """
        Open the fastq/fastq-zipped file for reading.
        """

        # If already open, return
        if self._is_open:
            return

        # Handle opening 1) a single, unzipped file
        if not self._is_zipped:
            self._debug_print(f"Opening text file '{self._infile.name}'")
            self._file_handles.append( open(self._infile, mode='rt') )
            self._is_open = True
            return

        # Handle opening 2) a gzipped file
        if self._zip_ext.casefold() in ['.gz', '.gzip']:
            self._debug_print(f"Opening gzip file '{self._infile.name}'")
            self._file_handles.append( gzip.open(self._infile, mode='rt') )
            self._is_open = True
            return

        # Handle opening 3) a zipped file
        if self._zip_ext.casefold() in ['.zip'] and zipfile.is_zipfile(self._infile):
            self._debug_print(f"Opening zip file '{self._infile.name}'")
            self._zipfile = zipfile.ZipFile(self._infile, mode='r')     # Note: zipfile opens only in binary (not text)

            # Inspect each potential inner file and open if fastq
            for file in self._zipfile.namelist():
                # if inner file a valid fastq file, open it and append to list of handles
                if file:
                    p = Path(file)
                    if p.suffix.casefold() in self.VALID_FILETYPE_EXTENSIONS:
                        self._debug_print(f"Opening zip interior source '{p.name}'")
                        self._file_handles.append( self._zipfile.open(file, mode='r') )     # Note: only opens in binary (not text)

            # Only successful if one or more file handles were added to _file_handles list.
            if len(self._file_handles) > 0:
                # Successful, so mark open and return
                self._is_open = True
                return

            else:
                # Unsuccessful, so close zip and fail out (below)
                self._zipfile.close()

        # Error if valid type hasn't been handled
        self._debug_print(f"Error opening file '{self._infile.name}'")
        raise ValueError(f"Error opening file {self._infile}.")


    def _is_infile_valid(self, infile: Path) -> (bool, str):
        """
        Test if 'infile' exists and has a valid naming scheme to properly id a fastq file.
        :param infile: A pathlib.Path for the file to test.
        :return: (valid: bool, reason: str)
        """

        filetype_error_str = f"Infile '{str(infile)}' needs a valid extension" \
                             f" ({', '.join(self.VALID_FILETYPE_EXTENSIONS)}) with optional zip extension" \
                             f" ({', '.join(self.VALID_ZIP_EXTENSIONS)}) or just (.zip) extension."

        # Is infile specified as a pathlib.Path?
        if not isinstance(infile, Path):
            return False, "'infile' must be a string or pathlib.Path."

        # File exists?
        if not infile.exists():
            return False, f"Input file '{str(infile)}' does not exist."

        # Recognized file type?
        exts = list(reversed(infile.suffixes))    # Create reordered (left to right) list of extensions

        # Must be at least 1 extension
        if not exts:
            return False, filetype_error_str

        # Manually iterate instead of for loop since order of extension appearance matters
        ext_iterator = iter(exts)
        try:
            # Get outer-most (first) extension
            ext_to_test = next(ext_iterator).casefold()

            # 1) Is file zipped/gzipped?
            if ext_to_test in self.VALID_ZIP_EXTENSIONS:
                self._is_zipped = True
                self._zip_ext = ext_to_test

                # Attempt to advance to next extension if present
                ext_to_test = next(ext_iterator).casefold()

            # 2) If not valid fastq extension (with or without optional gzip/zip), error out
            if ext_to_test not in self.VALID_FILETYPE_EXTENSIONS:
                return False, filetype_error_str

        # If iterator exhausts before expected extensions found, error out
        except StopIteration:
            # Zip is a special case - it can exist without a fastq filetype extension preceding it.
            # Gzip must be preceded by fastq filetype extension, though.
            if self._zip_ext != ".zip":
                return False, filetype_error_str

        # If we get here, valid filename and type exists
        return True, ""


    def _debug_print(self, str):
        """
        Includes debug print statements when module's _INCLUDE_DEBUG_PRINTS is True.
        :param str: String to print (when _INCLUDE_DEBUG_PRINTS is True)
        :return: None
        """
        if _INCLUDE_DEBUG_PRINTS:
            print(f">>{__name__}:", str, flush=True)

        return



class FastqRecordError(ValueError):
    """
    Exception for reporting fastq file record formatting errors.

    Public instance variables:
        record_number - The (ones-based) index of the erroneous record in the fastq file.
        header - The sequence identifier (as-read) of the erroneous record.
        sequence - The raw sequence data (as-read) of the erroneous record.
        quality_header - The quality header separator line (the '+' line) (as-read) of the erroneous record.
        quality - The Phred quality scores (as-read) of the erroneous record.
    """

    def __init__(self, record_number, header, sequence, quality_header, quality):
        """
        :param record_number: The (ones-based) index of the erroneous record in the fastq file.
        :param header: The sequence identifier (as-read) of the erroneous record.
        :param sequence: The raw sequence data (as-read) of the erroneous record.
        :param quality_header: The quality header separator line (the '+' line) (as-read) of the erroneous record.
        :param quality: The Phred quality scores (as-read) of the erroneous record.
        """
        super().__init__(f"Error in record #{record_number}, header={header}")

        self.record_number = record_number
        self.header = header
        self.sequence = sequence
        self.quality_header = quality_header
        self.quality = quality
