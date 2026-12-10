'''

Barcode counter for E11 Bio Pooled Library

'''

import yaml
from pathlib import Path
from pandas import DataFrame

from dna import rev_comp


def main():

    with open('output.yml', 'r') as ymlfile:
        config = yaml.safe_load(ymlfile)

    input_folder = config['serotypes']['input_folder']
    output_folder = config['serotypes']['output_folder']
    signatures = config['serotypes']['signatures']
    Path(output_folder).mkdir(parents=True, exist_ok=True)

    fastqs_to_search = [file for file in Path(input_folder).glob('*.fastq')]
    table_columns = ['Barcode', 'Count', 'Read hits that have been used previously']

    for fastq in fastqs_to_search:
        results_dict = compile_signature_hits(fastq, signatures)

        table_rows = []
        for barcode in results_dict:
            table_row = (barcode, results_dict[barcode][0], results_dict[barcode][1])
            table_rows.append(table_row)
        barcode_data_frame = DataFrame(table_rows, columns=table_columns)
        barcode_data_frame.to_csv(output_folder+'/'+fastq.name[:-6]+'_results.csv', index=False)


########################################

def compile_signature_hits(fastq, signatures):
    '''Count reads carrying each barcode's signatures.

    signatures: {barcode name: [signature substring, ...]}, lowercase
    returns:    {barcode name: [read hits, hits on an already counted read]}

    The second number depends on the order of `signatures`; see README.md.
    '''
    results_dict = {barcode: [0, 0] for barcode in signatures}
    used_reads = set()

    line_counter = 0
    
    with open(fastq, 'r') as read_fastq:
        for line in read_fastq:
            line_counter += 1
            if line_counter % 4 == 1:
                seq_name = line.rstrip()
            elif line_counter % 4 == 2:
                seq = line.rstrip()
            elif line_counter % 4 == 0:
                for barcode in signatures:
                    if search_for_hits(seq, signatures[barcode]):
                        results_dict[barcode][0] += 1
                        if seq_name in used_reads:
                            results_dict[barcode][1] += 1
                        else:
                            used_reads.add(seq_name)
    return results_dict

def search_for_hits(seq, barcode_signatures):
    # A read is a hit whichever strand it was sequenced on.
    seq = seq.lower()
    seq_rev_comp = rev_comp(seq)

    for signature in barcode_signatures:
        if signature in seq or signature in seq_rev_comp:
            return True
    return False


if __name__ == "__main__":
    main()
