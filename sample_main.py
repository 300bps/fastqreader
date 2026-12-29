# Simple usage example 2:
# -----------------------
from fastqreader import FastqReader, FastqRecordError, FastqRecord, FastqShortRecord
import sys
import time

print("** Simple Usage Example 2: Create a FastqRecord iterator and use it to read the sample FASTQ file. **")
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
