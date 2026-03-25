import argparse
from pysam import VariantFile


def af_calculate(record):
    """
    Calculate the Allele Frequency (AF) for a given VCF record.

    Uses the allelic depth (AD) and read depth (DP) fields from sample
    genotype data to compute AF = AD[ALT] / DP.

    Args:
        record: A pysam VariantRecord object.

    Returns:
        float or None: The calculated allele frequency, rounded to 2 decimal places.
    """
    new_af = None
    for call in record.samples.values():
        dp = call.get('DP')
        ad = call.get('AD')
        if dp is not None and dp != 0:
            if ad is not None:
                new_af = round(ad[1] / dp, 2)
    return new_af


def main(input_file, output_file):
    vcf_in = VariantFile(input_file, 'r')
    vcf_in.header.formats.add('AF', 1, 'Float', 'Allele Frequency, None = None')
    vcf_out = VariantFile(output_file, 'w', header=vcf_in.header)

    for record in vcf_in:
        new_af = af_calculate(record)
        for sample in record.samples:
            record.samples[sample]['AF'] = new_af
        vcf_out.write(record)

    vcf_in.close()
    vcf_out.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Calculate and add AF values to VCF sample fields.')
    parser.add_argument('--input', dest='input_file', required=True, help='Path to the input VCF file.')
    parser.add_argument('--output', dest='output_file', required=True, help='Path to the output VCF file.')
    args = parser.parse_args()

    main(args.input_file, args.output_file)
