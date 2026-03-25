import argparse
from pysam import VariantFile


def dp_check(record):
    """
    Check whether a variant passes the read depth (DP) filter.

    A variant is flagged if ALL samples have DP < 30, indicating
    insufficient sequencing depth across the cohort.

    Args:
        record: A pysam VariantRecord object (from a merged VCF).

    Returns:
        bool: True if the variant fails the DP filter (all samples < 30).
    """
    line = [call.get('DP') if call.get('DP') is not None else 0 for call in record.samples.values()]
    if all(value < 30 for value in line):
        return True
    return False


def af_check(record):
    """
    Check whether a variant passes the allele frequency (AF) filter.

    A variant is flagged if more than half of the samples with non-null AF
    have AF < 0.3. Requires prior processing with af_calculation.py.

    Args:
        record: A pysam VariantRecord object (from a merged VCF).

    Returns:
        bool: True if the variant fails the AF filter.
    """
    af_number = 0
    fail_number = 0

    for call in record.samples.values():
        af_value = call.get('AF')
        if af_value is not None:
            af_number += 1
            if af_value < 0.3:
                fail_number += 1
        else:
            af_value = 0

        if af_number > 0 and fail_number > af_number / 2:
            return True
        elif af_number == 0:
            return True

    return False


def main(input_file, output_file):
    vcf_in = VariantFile(input_file, 'r')

    vcf_in.header.filters.add('DP30', None, None, 'All samples in the variant have DP below 30')
    vcf_in.header.filters.add('AF03', None, None, 'More than half of samples in the variant have AF below 0.3')

    vcf_out = VariantFile(output_file, 'w', header=vcf_in.header)

    for record in vcf_in:
        filters = set()

        if dp_check(record):
            filters.add('DP30')

        if af_check(record):
            filters.add('AF03')

        if filters:
            record.filter.clear()
            for f in filters:
                record.filter.add(f)
        else:
            record.filter.clear()
            record.filter.add('PASS')

        vcf_out.write(record)

    vcf_in.close()
    vcf_out.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Apply DP and AF quality filters to a merged VCF file.')
    parser.add_argument('--input', dest='input_file', required=True, help='Path to the input VCF file.')
    parser.add_argument('--output', dest='output_file', required=True, help='Path to the output VCF file.')
    args = parser.parse_args()

    main(args.input_file, args.output_file)
