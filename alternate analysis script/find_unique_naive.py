"""

Find minimal unique substrings across a list of strings.

A substring of strings[i] is *unique* if it occurs in strings[i] and in no
other string. It is *minimal* if removing a character from either end makes
it non-unique.

Method: Iterate over strings and characters, check uniqueness. Pure Python, no dependencies.

Usage:
    python3 find_unique_naive.py /path/to/file/input.fasta      # accepts input in FASTA format, can use .fa suffix

"""

import sys


#### Command ####

def main():
    if len(sys.argv) > 1:
        if sys.argv[1].endswith('.fa') or sys.argv[1].endswith('.fasta'):
            string_dict = read_fasta(sys.argv[1])
            maximum_size = 25 # Largest size you want the unique substrings to be
            minimum_size = 20 # Smallest size you want the unique substrings to be
            substring_dict = find_minimal_unique(string_dict, maximum_size, minimum_size)
            save_to_file(substring_dict)
        else:
            sys.exit('Please use FASTA format')
    else:
        sys.exit('No file indicated')

#################

def read_fasta(input_file):
    # Returns a dictionary with name:string
    string_dict = {}
    with open(input_file) as r:
        for line in r:
            if line.startswith('>'):
                string_name = line[1:].rstrip()
                string_dict[string_name]=''
            else:
                string_dict[string_name]+=line.rstrip().lower()
    return string_dict

def find_minimal_unique(string_dict, maximum_size, minimum_size):
    # Returns a dictionary with name:list of minimal unique substrings
    substring_dict = {}
    
    for string in string_dict: # For every string
        substring_dict[string] = []
        for start_index in range(len(string_dict[string])-minimum_size+1): # slide along the string
            for end_index in range(minimum_size+start_index, min(maximum_size+start_index, len(string_dict[string]))+1): # and slide along different sequence lengths
                for checker in string_dict: # check if selected sequence is present in other strings and their reverse complements
                    if checker == string: # don't need to check against self
                        continue
                    if string_dict[string][start_index:end_index] in string_dict[checker]: # found our candidate in another string
                        break
                    if string_dict[string][start_index:end_index] in rev_comp(string_dict[checker]): # found our candidate in the reverse complement
                        break
                else: # we've gone through all other strings and their rev comp without breaking
                    candidate = string_dict[string][start_index:end_index]
                    found = substring_dict[string]
                    if candidate not in found and not any(e in candidate for e in found): # no duplicates and nothing that contains a previous entry
                        substring_dict[string] = [e for e in found if candidate not in e] # rebuild list w/out strings that contain candidate
                        substring_dict[string].append(candidate)
                    break # don't bother looking at larger candidates with same start index
    
    return substring_dict

def save_to_file(substring_dict):
    # Outputs substring dictionary to output.yml file
    with open('output.yml', 'w') as w:
        w.write('serotypes:\n')
        w.write('    input_folder: input\n')
        w.write('    output_folder: output\n')
        w.write('    signatures:\n')

        for string in substring_dict:
            w.write('        '+string+':\n')
            for substring in substring_dict[string]:
                w.write('            - '+substring+'\n')
    return

def rev_comp(seq):
    # Converts seq to reverse complement
    seq = seq[::-1]
    comp_dict = {'a':'t', 'c':'g', 'g':'c', 't':'a', 'n':'n', 'r':'y', 'y':'r', 's':'w', 'w':'s', 'k':'m', 'm':'k', 'b':'v', 'd':'h', 'h':'d', 'v':'b'}
    comp_seq = ''
    for base in range(len(seq)):
        comp_seq += comp_dict[seq[base]]
    return comp_seq


if __name__ == "__main__":
    main()
