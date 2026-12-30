**FASTQ File Reader:**
---------------
The purpose of this package is to simplify access to FASTQ file data by providing a FastqReader object that allows
lazy iteration over a FASTQ file's contents. FASTQ files can be huge, and this can make reading the entire file into
RAM prohibitive. By providing an iterator over the file, this package allows reading and using each record one at a 
time instead of all at once.

The FASTQ files that are supported may may be a simple text file, a gzipped FASTQ file, or a zipped FASTQ file. 
The extension(s) of the file indicate the contents and any optional compression.
Valid FASTQ file extensions are '.fastq' or '.fq'. Valid compression file extensions are '.gz', '.gzip', or '.zip'.
See the examples below.

Begin by creating a FastqReader object for the desired valid FASTQ file to be read. If the file can't be found or
has an invalid name/extension/type, a ValueError exception will be raised upon attempted creation of the FastqReader 
object. Once a valid FastqReader object is created, it may be used to iterate over the Fastq records in the file. 
Examples include simply using it in a for loop or manually iterating over it. The object performs minimal validation of 
the FASTQ format, but can be configured to throw a FastqRecordError exception for any record errors that are detected.

Because FastqReader implements the iterator/iterable protocols, it "lazily" reads each record as requested instead
of reading them all into memory at one time. This requires far less memory than reading entire FASTQ files at one time. 
FastqReader supports the context manager protocol and can be used in 'with' blocks.
 
#### Filetype / filename examples:
  * Uncompressed text file: file.fq, file.fastq
  * Gzip-compressed file: file.fq.gz, file.fq.gzip, file.fastq.gz, file.fastq.gzip
  * Zip-compressed file: file.zip, file.fq.zip, file.fastq.zip

#### Simple usage example 1:
```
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
```

#### Simple usage example 2:
```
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
```

#### Attribution for sample data file: 'sample.fastq'
File 'sample.fastq' is excerpted from 'SRR12132977.fastq.gz', a FASTQ file made available 
by EMBL-EBI, the European Molecular Biology Laboratory-European Bioinformatics Institute.
