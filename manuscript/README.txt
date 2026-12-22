Mahler orders 21 and 20 for Ding's modulus-eight indicator Stern series
Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Run tectonic note.tex (Tectonic 0.17.0), or run pdflatex note.tex twice.
The bibliography is included in the source.

Run python3 check.py with Python 3.8 or later and assertions enabled.
The script computes the coefficient matrix from the original recurrence
through degree 100. It also constructs the two digit matrices from the
residue pairs and checks the observation minors at 2 modulo 101.
The six residues in order are 61, 100, 17, 81, 98 and 51.
The argument extending the coefficient test to all degrees is in Lemma 2.
Theorem 1 gives the least orders and the signed-minor equation.
Corollary 3 gives a written proof of the inhomogeneous minimum.
The second output line checks its adjugate row modulo 101 at x = 2.
The last coefficient is 83 and the right-hand side is 17.
