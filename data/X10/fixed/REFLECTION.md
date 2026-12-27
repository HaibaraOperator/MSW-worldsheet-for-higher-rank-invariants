# Cubic discrepancy and a fixed-slope reflection test

[Rank-two equations](reflection_rank_two.csv) · [Cubic coefficients](reflection_cubic.csv) · [Section moments](reflection_moments.csv) · [Flag weights](reflection_flags.csv) · [Degree nine](reflection_nine.csv)

The disputed coefficient is $P^+_{3,7}$. The proposed fixed-slope calculation gives **1753507272482528**. It differs from the earlier geometric count by 1,440. The input to this step stops at cubic loss six. The higher cubic tail and the period table are absent from the determining equation. The implementation is defect_reflection.py in the calculation archive.

This is a conditional resolution of the discrepancy. The fixed-flag model was developed with previous answers available for testing. In particular the numerical pattern in the period comparison suggested looking for a reflection identity. Agreement is a consistency check, not a proof of the signed weights or of the source of the earlier excess or deficit. The calculation below requires neither a supplied GV number nor a formula relating two stability chambers.

## What is assumed

Fix ordinary slope $1/2$ for rank-two sheaves with determinant $\mathcal O(1)$. Write $M_c(n)$ for their proposed signed counts after stripping the point factor $p_X^2$, where $c$ is the second Chern number and $n=\chi$. All coefficients below use the conventions in the calculation archive. There are two extra geometric hypotheses.

1. Split a torsion-free sheaf into its reflexive hull and its one-dimensional quotient, keeping the finite correction from the transpose resolution. Assume Serre duality identifies the point-stripped hull contribution with its reflected value. The centre in this convention is $n\leftrightarrow 6-c-n$. Indeed $\chi(E(-1))-\chi(E)=c-6$, and the length of the first Ext sheaf accounts for the defect of a reflexive hull under duality.
2. Assume the following logarithmic quotient rule up to degree two. For a fixed hull and a pure quotient of degree $d$ and characteristic $k$, the connected section integral minus its dual has weight $(2k-d)J_d(k)$, with $J_1=P$ and $J_2(k)=J-\mathbf1_{2\mid k}P/4$. Disjoint degree-one images enter as the ordinary symmetric product. This is an assumption on integrating quotients at the same slope. It includes the diagonal and the vertex of the rank-two hull.

For a bundle $F$ and a pure sheaf $S$, the equality of the uncut projective difference to $2k-d$ follows from Riemann–Roch for $F^\vee\otimes S$ and curve duality with $F^\vee(1)=F$. At degree one a nonzero map generates generically on an integral support. At degree two a failed generation can have a saturated image of degree one. Removing such flags suggests taking the connected coefficient. Extending this argument across non-locally-free hulls, coincident curves and all finite enhancements with the prescribed weights is the main gap. This assumption is exposed separately from the linear algebra.

The two numbers $P=231200$ and $J=-12215785600$ follow from the geometric degree-one and degree-two series. For example let
$$
 B(k)=P^+_{2,k+3}-\tfrac12\sum_i P^+_{1,i}P^+_{1,k+2-i}.
$$
Use zero outside the nonnegative loss range. Then $J=B(1)-B(-1)$. The code checks $B(k)-B(-k)=kJ_2(k)$ for $1\le k\le14$. No rank-two quotient data are used to determine $J$.

## The finite difference

Choose the positive representatives of each opposite pair by putting
$$
 A(k)=(2k-1)_+ P,\qquad
 D(k)=(2k-2)_+J_2(k)-\tfrac12\sum_i A(i)A(k-i).
$$
Here $x_+=\max(x,0)$. Put $M_1(3)=M_1(2)=1$ and all other $M_1$ equal to zero from the vertex presentation. With the point-stripped $M_2$ from the previous width-three calculation define
$$
 T(n)=\sum_i A(4-i-n)M_2(4-i)+D(3-n)+D(2-n).
$$
The reflection test is
$$
 M_3(n)-M_3(3-n)=T(n)-T(3-n).
$$

The subtraction of half the square avoids counting a pair twice. In degree one, removing $A M_1$ from $M_2$ leaves a symmetric sequence. In degree two, a pair contributes $A^2M_1/2$ on the symmetric part, while $A M_2$ already contains $A^2 M_1$. Thus the term to subtract is $A^2M_1/2$. Equivalently, if the full rank-one quotient series is $A+S$ with $S$ symmetric, the difference of the symmetric-product terms comes from $A^2/2+AS$ alone. The remainder $S^2/2$ cancels in the reflection. This is a coefficientwise finite identity given the quotient hypothesis. All sums in the tested range are bounded by support.

For $i=0,\ldots,7$ the inputs $M_2(4-i)$ are
$$
 (18,-1725,271979,923075,1849618,12P,16P,20P).
$$
The last term continues the degree-one quotient computation at characteristic six. Their reflection differences are $4(i-2)P$. At $n=1,0$ the predicted $M_3$ differences are 10933821200 and 139708574800, in agreement with the two independent lower rows before applying the equation at $n=-1$.

## The cubic input is solved at $n=-1$

Write $i=6-n$. Untwist to the triple $(2,1,-5)$ where the last entry is twice the second character. Its eligible shorter flags consist of the unit and double unit at parameter four and the degree-one kernel at parameter one. For $\rho_j$ the signed rank-one MSW coefficient let $K_0=3$, $K_s=\binom{1+s}2 P$ for $s>0$. Then
$$
 M_3(6-i)=(6-i)P^+_{3,i}
 -\tfrac{(6-i)(7-i)}2\rho_i+
 \sum_{j=0}^{i-3}(7-2j)\rho_j K_{i-3-j}+L_i.
$$
The remaining row $L_i$ is the negative rank-two section moment at width three, second character $+1/2$ and characteristic $10-i$, using the finite transpose identity. At $i=7$ it is determined by the [characteristic-three calculation](THIRD.md). Both shorter surface presentations there need only degree one and two.

At $i=7$ the lower unit term vanishes. The kernel and terminal are $48218324856925$ and $1705878152984269$. The reflected answer is $M_3(-1)=1621466+589203737200=589205358666$. Thus
$$
 P^+_{3,7}=48218324856925+1705878152984269-589205358666 .
$$
As a check, using the old coefficient instead would change this equation by 1,440.

## Completing the cubic and returning to width three

Let $F(n)$ be the coefficient of the disconnected terms $P_1P_2-P_1^3/3$ at Euler characteristic $n$, where the loss shifts of degrees one and two are one and three. Put $B_3(n)=P^+_{3,6+n}-F(n)$. Use the same connected curve duality with tensor by $\mathcal O(1)$, so the two nonzero classes modulo three give the same value per section. In the zero class take the rational triple-cover term $P/9$. This additional connected-curve assumption gives
$$
 B_3(n)-B_3(-n)=n\bigl(B_3(1)-B_3(-1)+\mathbf1_{3\mid n}P/9\bigr).
$$
The computed unit difference is 1700894366474400. This number is inferred from the fixed geometry. The formula yields all 44 entries at losses 7 through 50, each $1440(i-6)$ above the earlier geometric curve integral. At $n=-2$ in the rank-two equation, the now available $P^+_{3,8}$ fixes $L_8=18491345680570361$.

At width three and $N=2$ the virtual polynomial is $(1+y^{-1})^2(ay^3+by^2+cy+d+ey^{-1})$. The rank-three, rank-two, rank-zero and rank-minus-two terms are now known. For the negative extreme compare three-planes on degree-two sheaves of characteristic five with the single-section count. The stable part has five sections and contributes $\binom53J$. The two degree-one cases use the following incidence assumption. A regular two-section low factor with upper characteristic $t=3$ has correction $2t(t-1)$. A canonical low pencil with $t=4$ instead contributes $t(2t-1)$. For the latter, write $\alpha,\alpha+u$ for the two extension dimensions and $r$ for the connecting rank. The excluded planes have weight $t\alpha-r$, the reverse and split terms have weights $t(\alpha+u)$ and $t(2(t-1)-u)$, and the assumed canonical lift has weight $t-r$. Their sum after exclusion is $t(2t-1)$. The resulting negative extreme is
$$
 e=10J+12P^2+28\cdot3P=519302844800.
$$
This extends the lower-order assumptions about canonical lifts and saturation. The [five multipliers](reflection_moments.csv) give $Y_1=-9234744794128733274$ and $Y_{-1}=-9165357008867641858$. With the earlier flags and free points restored they predict $W_{4,9}=-17401400356450711482$ and $W_{5,11}=-10644945477048619042$.

## Degree nine

The first equality uses the same proper groups as the lower loss. Put $L_i=(4-i)\rho_{1,0,i}$, $H_i=(8-i)\rho_{2,1,i}$, with $Y,Z$ the two point-stripped residuals after their earlier groups. Subtract $L$ from the first series and $H+L^2/2+YL$ from the second. The proper correction at order $j$ is the coefficient at $j-1$ of $LH+L^3/6+YH+YL^2/2+ZL$. Convolve the sum of all groups with $p_X$. The two shorter kernel terms and the terminal are in [the count table](reflection_nine.csv). At loss 22 the translated characteristic is nine and the terminal vanishes. At loss 23 it is eight. Restore $p_X^2$ on $45,3690650$ to obtain $45,3664730$ before applying the pairing. The opposite rank-one terminal is $\binom83=56$. The two values are $121027849337$ and $1769483984550$.
