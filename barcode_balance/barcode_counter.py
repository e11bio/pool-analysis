'''

Barcode counter for E11 Bio Pooled Library

'''

import yaml
from pathlib import Path
from pandas import DataFrame


def main():

    with open('output.yml', 'r') as ymlfile:
        config = yaml.safe_load(ymlfile)

    input_folder = config['serotypes']['input_folder']
    output_folder = config['serotypes']['output_folder']
    Path(output_folder).mkdir(parents=True, exist_ok=True)

    fastqs_to_search = [file for file in Path(input_folder).glob('*.fastq')]
    table_columns = ['Barcode', 'Count', 'Read hits that have been used previously']

    for fastq in fastqs_to_search:
        results_dict = compile_signature_hits(fastq, config)

        table_rows = []
        for barcode in results_dict:
            table_row = (barcode, results_dict[barcode][0], results_dict[barcode][1])
            table_rows.append(table_row)
        barcode_data_frame = DataFrame(table_rows, columns=table_columns)
        barcode_data_frame.to_csv(output_folder+'/'+fastq.name[:-6]+'_results.csv', index=False)


########################################

def compile_signature_hits(fastq, config):
    results_dict = {}
    used_reads = set()
    for signature in config['serotypes']['signatures']:
        results_dict[signature] = [0, 0]

    line_counter = 0
    
    with open(fastq, 'r') as read_fastq:
        for line in read_fastq:
            line_counter += 1
            if line_counter % 4 == 1:
                seq_name = line.rstrip()
            elif line_counter % 4 == 2:
                seq = line.rstrip()
            elif line_counter % 4 == 0:
                seq_qual = line.rstrip()
                for signature in config['serotypes']['signatures']:
                    if search_for_hits(seq, config, signature):
                        results_dict[signature][0] += 1
                        if seq_name in used_reads:
                            results_dict[signature][1] += 1
                        else:
                            used_reads.add(seq_name)
    return results_dict

def search_for_hits(seq, config, signature):
    seq = seq.lower()
    seq_rev = seq[::-1]
    comp_dict = {'a':'t', 'c':'g', 'g':'c', 't':'a', 'n':'n', 'r':'y', 'y':'r', 's':'w', 'w':'s', 'k':'m', 'm':'k', 'b':'v', 'd':'h', 'h':'d', 'v':'b'}
    seq_rev_comp = ''
    for base in range(len(seq)):
        seq_rev_comp += comp_dict[seq_rev[base]]

    for signature in config['serotypes']['signatures'][signature]:
        if signature in seq or signature in seq_rev_comp:
            return True
    else:
        return False


if __name__ == "__main__":
    main()
