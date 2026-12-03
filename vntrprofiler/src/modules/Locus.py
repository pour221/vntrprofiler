import pandas as pd
from Bio.Seq import Seq
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from rapidfuzz import fuzz

class Locus:
    """
    Encapsulation Locus logic. Store locus name, primers from table, primers combinations (forward and reverse),
    searching type (fuzzy or not) and found locus sequence (or just ''). Performs locus searching
    """

    def __init__(self, name: str, primers: list[Seq], fuzz_search=False, fuzz_threshold=99) -> None:
        """
        To initialize Locus object required: locus name and  two primers as a list (forward and reverse). Additional turn
        on fuzzy search and its threshold
        :param name: str, locus name
        :param primers: list with two Seq objects
        :param fuzz_search: bool, turn on fuzzy search
        :param fuzz_threshold: int, fuzzy search threshold
        """
        self.locus_seq = ''
        self.name = name
        self.is_fuzz = fuzz_search
        self.fuzz_threshold = fuzz_threshold
        self.primers = [Seq(i) for i in primers]
        self.primers_combinations = self.get_possible_combinations()


    def __repr__(self):
        return f'name={self.name}, primers={self.primers}, seq={self.locus_seq}'

    def get_possible_combinations(self) -> list[list[Seq]]:
        """
        Combines two primers to prepare for searching into 5'->3' and 3'->5' directions
        :return: list[list[Seq]]
        """
        forward_primer, reverse_primer = self.primers
        combination = [[forward_primer, reverse_primer.reverse_complement()],
                       [reverse_primer, forward_primer.reverse_complement()]]
        return combination

    @staticmethod
    def fuzz_search(fasta: str | Seq, primer: Seq, threshold=99) -> int:
        """
        Fuzzy search using sliding window algorithm and fuzz.ratio (about Levenshtein distance)
        :param fasta: str or Seq, where to find
        :param primer: Seq, what to find
        :param threshold: int, what precision
        :return: -1 if it does not found and another int if found
        """
        if not primer or not 0 <= threshold <= 100:
            raise ValueError("Invalid primer or fuzzy threshold")
        
        best_score = -1.0
        pos = -1
        
        for start in range(len(fasta) - len(primer) + 1):
            score = fuzz.ratio(str(fasta[start:start + len(primer)]), str(primer))
            if score >= threshold and score > best_score:
                best_score, pos = score, start
        return pos

    def _primer_hits(self, ctg: Seq, primer: Seq):
        """
        Yield (position, similarity) in coordinate order.
        """
        if not primer:
            raise ValueError("Primer must not be empty")
        
        if not self.is_fuzz:
            start = ctg.find(primer)
            while start != -1:
                yield start, 100.0
                start = ctg.find(primer, start + 1)
            return
        
        if not 0 <= self.fuzz_threshold <= 100:
            raise ValueError("Fuzzy threshold must be between 0 and 100")
        
        sequence, query = str(ctg), str(primer)
        for start in range(len(sequence) - len(query) + 1):
            score = fuzz.ratio(sequence[start:start + len(query)], query)
            if score >= self.fuzz_threshold:
                yield start, score
    
    def find_primers(self, ctg: Seq) -> list | None:
        """
        Searching for locus (using both primers) using str.find or Locus.fuzz_search
        :param ctg: Seq
        :return: list with found position (coordinates) AND last primer seq (to determine its length if advance) or
        None if not found
        """
        for first, second in self.primers_combinations:
            first_hits = iter(self._primer_hits(ctg, first))
            pending = next(first_hits, None)
            best_first = None
            best_pair = None
            best_score = -1.0

            for end, second_score in self._primer_hits(ctg, second):
                while pending is not None and pending[0] + len(first) <= end:
                    if best_first is None or pending[1] > best_first[1]:
                        best_first = pending
                    pending = next(first_hits, None)
                if best_first is None:
                    continue
                score = best_first[1] + second_score
                if score > best_score:
                    best_score = score
                    best_pair = [best_first[0], end, first, second]
                if best_score == 200.0:
                    break
                
            if best_pair is not None:
                return best_pair
            
        return None

    def find_locus(self, fasta: list) -> None:
        """
        Start searching in all contigs in fasta file
        :param fasta: list with contigs (from SeqIO.parse)
        :return: None
        """
        locus = ''
        for ctg in fasta:
            locus_positions = self.find_primers(ctg.seq)
            if locus_positions is None:
                continue
            
            start, end, first_primer, second_primer = locus_positions
            locus = ctg.seq[start:end + len(second_primer)]
            break

        self.locus_seq = Seq(locus)


