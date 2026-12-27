# Conditional reconstruction of all rank-four poles

[Middle sector](equal_next_middle.csv) · [Degree 26](closure_26.csv) · [Boundary response](closure_middle.csv) · [Last equation](closure_adjacent.csv) · [Checks at 24 and 25](closure_crosscheck.csv) · [Full series through grade 256](closure_rank4_j256.csv.gz)

The geometric branch fixes 21 of the 26 poles at rank four. The GV-assisted branch gives numerical values for all 26, subject to the ordinary signed-incidence hypotheses, the virtual subspace factor and the chosen modular completion. The calculation never invokes a wall-crossing formula. The weighted filtrations are hypotheses about fixed presentations. A proof that they compute the physical index is still needed.

## What the added information fixes

Write $M=\Omega_{4,2}[5]$, $X=\Omega_{4,2}[6]$, $Y=\Omega_{4,2}[7]$, $A=\Omega_{4,0}[8]$ and $Z=\Omega_{4,1}[8]$, using primitive indices. The [new section calculation](MIDDLE.md) gives $M,X,Y$ geometrically. Degree 24 fixes $\Omega_{4,0}[7]=339491525883004$. Degree 25 fixes $\Omega_{4,1}[6]=-11606494508816$ and $\Omega_{4,1}[7]=-944242946982128$. There is one modular relation between $A$ and $Z$ once those data are fixed.

| Index | Value | Main determination |
|---|---:|---|
| $M$ | 700200232306 | Fixed middle sector |
| $X$ | −171697983444920 | Fixed middle sector |
| $Y$ | 24670784260661390 | Fixed middle sector and degree-26 check |
| $A$ | −265929184017572500 | Marked-kernel equation |
| $Z$ | 417290412595333424 | Modular relation |

The [pole table](fixedgv_poles.csv) also gives the rational indices. In particular $A$ has proper cover $-3429408$ and $X$ has proper cover $-4344943/16$.

## Rebuilding the high-genus boundary

Put $\delta=M-700207172341$. Using the [earlier boundary](degree26_boundary_affine.csv) at $X=0$ as the reference, the changes in degrees $(26,132)$ and $(26,131)$ in the order (degree, genus) are $49\delta$ and $-12838\delta-48X$. All higher genera agree. The code regenerates the [222 boundary entries](closure_gv.csv) and checks the product against the logarithmic derivative. The first two losses, 220 and 221, are boundary prescriptions. Agreement with their own inversion provides an arithmetic check only.

The [period integration](period130.csv) through genus 130 uses boundary data only up to degree 25. It stays fixed here. At degree 26, loss 222, the first genuinely new test is
$$
 12480X+47Y+1662521\delta=-983275511095444505 .
$$
The coefficient of $Y$ is the diagonal 47. The [tests](closure_middle.csv) vary $M$ and $X$ separately and include the old reference point. The geometric triple satisfies the equation exactly. This comparison tests a combination of the three entries and cannot fix all three by itself.

## The marked-kernel equation

For the corrected inputs the modular obstruction gives
$$
 2A+Z=-114567955439811576 .
$$
At the next loss the [marked-kernel count](degree26_next_count.csv) is $63\cdot229472+10692=14467428$. The direct quotient sum, using the modular continuation of the rank-four series, yields
$$
 W_{26,223}=-269120334225768902572-1012A .
$$
The coefficient is nonzero and the solution is integral. The program checks the slope at $A=0,1$, the solution and a displacement by $-7$, using both explicit sums and polynomial products. Only grades through four of the rank-five charged series enter this equation. The next loss uses grade five as well and predicts $W_{26,224}=-8191040766$. This last number is a test target. No separate geometric value for it was assumed in solving the system.

As a check, the two higher-loss proposals at degrees 24 and 25 give exactly $A,Z$ when inverted separately. Their ordinary counts are $23082584628019$ at loss 188 and $-247732779974548$ at loss 205. The earlier incompatibility test used the old $M$. Neither proposal is used to solve the two equations above. Both share lower inputs and parts of the geometric model.

## Fourier expansion

For a separate test use the 27 Jacobi kernels through grade 256. First refit the modular parts at ranks two and three in the Jacobi convention. This decomposition can vary with the kernel convention even when the full rational indices agree. Verify every lower-rank coefficient against the fixed geometric series. Form the four rank-four terms for partitions $1+3$, $2+2$, $1+1+2$ and $1+1+1+1$. Subtract their sum on the polar domain, solve for the [25 modular coefficients](closure_modular.csv), check the obstruction and all forbidden powers, and restore the mock terms. Proper covers are then subtracted from the rational index.

The [result](closure_rank4_j256.csv.gz) has 771 rows with separate columns for each contribution. All primitive coefficients are integers. The 195 rows through grade 64 coincide with the separate affine calculation. The exact reconstruction can be continued with higher-order Jacobi kernels. The file supplied here stops at grade 256.

The earlier rank-four determinant gives a different $M$. The combined section and period checks favor the revised value, but they do not identify the omitted local stratum or prove the virtual-weight assumption. The [other branch differences](closure_comparison.csv) are tracked separately.
