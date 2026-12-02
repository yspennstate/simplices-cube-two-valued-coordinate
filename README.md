# Simplices in a cube with a coordinate taking two values

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and
Engineering, The Hebrew University of Jerusalem.

Zenodo: https://doi.org/10.5281/zenodo.24751343

For a simplex S in the cube Q_n, let xi(S) be the absorption index of Q_n by S and ||P_S|| the norm of the linear
interpolation projector at the vertices of S. We show that if the vertices of S take only two values in some
coordinate, m >= (n+1)/2 of them sharing one of the values, then xi(S) >= 1 + (n+1)(m-1)/m, and hence
||P_S|| >= 3 - 2/m. For simplices with vertices at vertices of the cube in even dimension n this gives
xi(S) >= n + 2/(n+2), which equals the minima 13/3 and 25/4 found by complete search by Nevskii and Ukhalov for n = 4
and n = 6; on the class of simplices with a two-valued coordinate it is attained in every even dimension. In Q_4 all the bounds are attained, so the values 7/3 and 13/3 of Nevskii and Ukhalov are the minima over
all simplices with a coordinate taking two values, and a simplex optimal for either quantity takes at least three
values in every coordinate; the same holds for xi in Q_6. In even dimension we also give a quantitative form of the
parity argument of Nevskii and Ukhalov: if xi(S) is close to n, every coordinate has a vertex value far from both ends
of its range.

Contents

- `paper/main.tex`, `paper/main.pdf`: the paper.
- `code/check_two_level.py`: the computer check of Section 5, in exact rational arithmetic with the Python standard
  library only. Output in `code/check_two_level.out`.

Run it with `python check_two_level.py` from the `code` folder. The check is not part of any proof.

The attainment in every even dimension uses the tree simplices of the companion paper
"Perfect simplices in odd-dimensional cubes and the strictness threshold for linear interpolation",
https://doi.org/10.5281/zenodo.24708268 (https://github.com/yspennstate/perfect-simplices-odd-dimensional-cubes).
