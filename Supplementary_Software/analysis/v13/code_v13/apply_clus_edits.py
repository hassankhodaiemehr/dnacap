"""Apply the v14 clustering-check results to ncomms_v12b/latex (run from ncomms_v12b/latex)."""
import re
def sub(f, a, b):
    s = open(f).read(); assert s.count(a) == 1, (f, a[:70], s.count(a)); open(f, 'w').write(s.replace(a, b))
s = open('nc_body.tex').read()
i = s.index('Second, clusters need not coincide with strands.'); j = s.index('Third, errors can depend on sequence context.')
s = s[:i] + r"""Second, clusters need not coincide with strands.
We repeated the benchmark on the seven pools decoded with ideal clusters, with a design-free clustering inside every
trial: the subsampled reads of all \(1{,}500\) designs were pooled and clustered without labels (MinHash
locality-sensitive hashing, edit-distance verification and union--find, tuned per dataset on reads not used in the
benchmark; Methods), with purity \(0.991\)--\(1.000\) and recall \(0.91\)--\(1.00\).
Our receiver then needed the same coverage as with ideal clusters on four pools and \(0.25\)--\(0.75\) reads more on
three, most on the photolithographic Antkowiak pool, whose deletions make clustering hardest; Trellis BMA needed
\(0\)--\(1\) read more, and the saving of our receiver stayed at \(7\)--\(42\%\) (Supplementary Table~\ref{stab:clus};
\(5{,}020\) trials with the statistical rule of the main benchmark).
The DNAformer datasets come with their authors' binning, so their results include a practical clustering from the start.
These are still ordered-cluster experiments: each cluster is placed at its code position using the designs, so index
recovery, its errors and its overhead are not included.
""" + s[j:]
open('nc_body.tex', 'w').write(s)
s = open('nc_methods.tex').read()
i = s.index(r'\emph{Clustering.}'); j = s.index(r'\emph{Context.}')
s = s[:i] + r"""\emph{Clustering.} In every trial of the clustering check, the subsampled reads of all designs of the strand set are
pooled and shuffled. MinHash signatures of their \(k\)-mer sets, in \(16\) or \(24\) locality-sensitive-hashing bands of
two hashes, define candidate pairs, which are joined if their edit distance is below \(\theta N\) and merged by
union--find; singletons are attached to the nearest multi-read cluster (\(k\)-mer voting among cluster
representatives, edit-distance verification). The parameters (\(k=6\) or \(8\), \(\theta=0.2\)--\(0.4\), number of bands)
were chosen per dataset as the setting with the highest recall among those with purity at least \(0.995\), on strand
set~0 at the ideal-cluster threshold with a read subsample not used in the benchmark. Each design is then given the
largest cluster whose majority read comes from it, which places clusters at outer-code positions using the designs;
reads of other designs in that cluster are kept, and reads outside it are lost. Purity and recall are computed with
the design labels. Our receiver and Trellis BMA then decode as in the main benchmark, with the same strand sets,
read-collapsing settings and stopping rule (trial cap \(150\)). Clustering a strand set of \(1{,}500\) designs instead
of a whole pool removes only chance candidate pairs between designs, which the edit-distance verification rejects;
reads that map to no design are not included.
""" + s[j:]
open('nc_methods.tex', 'w').write(s)
sub('main.tex', r"(\texttt{trials.jsonl}, \(22{,}660\) benchmark and \(8{,}550\) earlier records)",
    r"(\texttt{trials.jsonl}, \(22{,}660\) benchmark, \(5{,}020\) clustering-check and \(8{,}550\) earlier records)")
