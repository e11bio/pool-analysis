'''

Reverse complement, shared by find_unique_naive.py and barcode_counter.py.

Both scripts have to agree on it. find_unique_naive rejects a candidate
signature that appears in another reference or in that reference's reverse
complement; barcode_counter then searches reads on both strands. If the two
disagree, the signatures one emits are not the ones the other looks for.

They did disagree. The logic was written out twice, and barcode_counter's
copy complemented the forward sequence instead of the reversed one, so every
reverse-strand read went uncounted (PR #8).

'''

COMPLEMENT = {'a': 't', 'c': 'g', 'g': 'c', 't': 'a', 'n': 'n',
              'r': 'y', 'y': 'r', 's': 'w', 'w': 's', 'k': 'm', 'm': 'k',
              'b': 'v', 'd': 'h', 'h': 'd', 'v': 'b'}


def rev_comp(seq):
    # Returns lowercase; every comparison in these scripts is lowercase.
    return ''.join(COMPLEMENT[base] for base in reversed(seq.lower()))
