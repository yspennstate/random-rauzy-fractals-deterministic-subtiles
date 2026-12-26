# Random Rauzy fractals as unions of deterministic Rauzy subtiles

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25112984.svg)](https://doi.org/10.5281/zenodo.25112984)

Current version on Zenodo: https://doi.org/10.5281/zenodo.25163988

Yitzchak Shmalo

## Abstract

Gohlke, Mitchell, Rust and Samuel attached a Rauzy fractal and its subtiles to every compatible irreducible Pisot random substitution, and asked whether these sets are the Rauzy fractal and unions of subtiles of a deterministic Pisot substitution. We show that they are. For a compatible, primitive, irreducible Pisot random substitution with Perron eigenvalue $\lambda$ there is a primitive deterministic substitution $\tau$ with Perron eigenvalue $\lambda^q$ for some $q\ge1$, together with a linear isomorphism between the contracting spaces, under which every subtile of the random substitution is a union of subtiles of $\tau$. The substitution $\tau$ acts on the gaps between the cut points of all realisations at once, and the proof shows that only finitely many gap types occur.

## Files

- `random-rauzy-fractals-deterministic-subtiles.tex`, [`random-rauzy-fractals-deterministic-subtiles.pdf`](random-rauzy-fractals-deterministic-subtiles.pdf): the paper.
- `gap_substitution.py`: builds the gap substitution of a compatible random substitution (gap states, the substitution
  on them, a terminal component, its period q, the alphabet H and the sets H_a).
- `check_example.py`: for random Fibonacci and random tribonacci, checks DN = M^q D exactly and compares, in the
  Hausdorff distance and at two depths, the deterministic unions of subtiles with the random subtiles, with a control
  against the subtiles of the other letters.
- `CHECK.log`: the output of `check_example.py`.

No computation is needed for the proof. The scripts use Python 3 and its standard library:

```
python3 check_example.py > CHECK.log
```
