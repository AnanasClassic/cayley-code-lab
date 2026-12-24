from pathlib import Path
from xmake import replace as sub
p=Path('../paper')
def write():
    s=(p/'localentropy.tex').read_text()
    s=sub(s,'Local affine sets in minimum-weight search','Column orders in minimum-weight search')
    s=sub(s,'Local affine sets and the cost of finding minimum-weight codewords','Column orders and local structure in minimum-weight search')
    s=sub(s,r'\begin{document}',r'''\newcommand{\OO}{\mathsf O}
\begin{document}''')
    s=s[:s.index('Local affine sets and the cost of finding')]+r'''Column orders and local structure\\in minimum-weight search}
{Exact exponents for random binary subcodes of product spaces}

\noindent\textbf{Abstract.}
A binary linear code is given by a parity-check matrix.
A common search permutes the columns of a generator, eliminates
and tests the resulting systematic rows. How much can one gain
solely by changing the distribution of the permutation?
For a uniform binary subcode of a product of bounded inner codes
we give sharp variational formulas for the limiting relative
weight at every exponential budget and the time exponent to reach
a true minimum. One local circuit of length at least three in a
positive fraction of blocks suffices for a strict loss from any
fixed independent exponential priorities. A correlated order
attains the better exponent with the very same row tests.

We also analyze the larger class of searches predicting
$2^{o(n)}$ patterns on $K$ independent linear measurements per
round, where $K$ is the dimension. The initial plans are independent
of the outer subcode. Products of local affine sets attain the
converse even when arbitrary global linear forms are allowed.
The small-budget endpoint is governed by generalized Hamming
weights. In a separate family a parity of two physical positions
strictly improves the exact-hit exponent over all coordinate
measurement plans. An information bound quantifies the effect of
choosing the plan adaptively.

\paragraph{Example.}
Suppose the inner encoder is the $[7,4,3]$ Hamming code and
the outer dimension is half the ambient dimension. Write $n$
for physical length. The estimated constants below are rounded
from rational enclosures in Section~\ref{sec:ordnumbers}.
\begin{table}[H]
\centering\small
\begin{tabular}{@{}lrrr@{}}
\toprule
Order & Weight$/n$ at $\log T=o(n)$ & $d/n$ & $\log_2 T_{\rm hit}/n$\\
\midrule
Uniform shuffle & .322230 & .142381 & .078372\\
Coordinated by blocks & .250000 & .142381 & .057784\\
\bottomrule
\end{tabular}
\caption{Limits on a typical code. $T_{\rm hit}$ denotes the
conditional expected number of rounds to an actual minimum.
For this family the coordinated order attains the best exponent
even among the stated linear measurement plans.}
\end{table}

\paragraph{Scope.}
The results concern returning a witness. They do not prove
minimality on a given input. For the direct comparison of orders
see Theorems~\ref{th:ordering} and~\ref{th:ordgap}.
The constructions have polynomial cost per round for fixed
inner codes. Searches with exponentially many trials per basis,
or unrestricted dependence on the outer code, require separate
analysis. Nothing here assumes that a better exponent for
structured codes improves the record on dense random codes.

'''+s[s.index(r'\input{le-model}'):]
    s=sub(s,r'\input{le-context}',r'''\input{ord-model}
\input{ord-proof}
\input{ord-gap}
\input{ord-numeric}
\input{ord-context}''')
    (p/'orders.tex').write_text(s)
    r=(p/'le-context.tex').read_text()
    r=sub(r,'The random-subcode model',r'''Search over permutations with the minimum row weight of a reduced
generator as fitness is explicit in Cuéllar et al.~\cite{perm}.
For any fixed binary code a minimum support is a circuit of the
check matrix. All but one of its columns can be extended to a basis
of the checks. The complementary information set meets the
support once, so a systematic row gives this word. Independent
uniform shuffles thus eventually find a minimum almost surely
at fixed length. This fact alone gives no exponent as length
grows. Theorem~\ref{th:ordgap} compares choices of orders in
that growing-length regime. Genetic search that uses fitness
feedback from the outer code need not fit that theorem.

The random-subcode model''')
    r=sub(r,r'\bibitem{barg}',r'''\bibitem{perm} M. P. Cuéllar, J. Gómez-Torrecillas, F. J. Lobillo
and G. Navarro. Genetic algorithms with permutation-based
representation for computing the distance of linear codes.
\arx{2002.12330}.
\bibitem{barg}''')
    (p/'ord-context.tex').write_text(r)
if __name__=='__main__':write()
