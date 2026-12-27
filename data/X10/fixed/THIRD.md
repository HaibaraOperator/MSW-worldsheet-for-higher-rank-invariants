# Width three at Euler characteristic three

[Moment equation](width_three_third.csv) · [Rank two](width_three_second.csv) · [Negative extreme](width_three_dual.csv)

This extends the subspace calculation at width three. It requires the same compact signed Euler weights, the section description and the finite-quotient duality rule. Here $P=231200$ and $p$ is the free point series. Write $P_{d,i}$ for the positive curve series and $Y_R$ for the terminal count of the presentation of rank $R$. The limiting second character per unit of degree is $1/6$.

## A fourth moment

The section bounds are $n,m\le3$, $n+m\ge3$. The contribution at rank $R$ is proportional to $\binom{n+m}{n-R}$. After factoring $(1+y^{-1})^3$, four coefficients $a,b,c,d$ suffice. With $U=Y_3$, $V=Y_{-3}$ and $Z=Y_0$,
$$
 a=U,\quad b=Y_2-3a,\quad d=V,\quad 3c=Z-a-3b-d.
$$
The code checks the two resulting equations for every allowed pair $(n,m)$. The rank-three surface with the shorter terms removed gives $Z=5210928169280812$. The degree-one kernel gives $U=84998830400$ from the coefficient at five after restoring three free point factors to $\binom{k}{3}P$.

## The positive rank-two row

Untwisting gives the triple $(2,1,-3)$ with twice the second character in the last slot. The ordinary Euler characteristic is $4-i$. Twisting raises it by five. The support calculation allows only a unit or two units against the opposite pencil. If $\rho_i$ is the rank-one residue, let
$$
 B_i=P_{2,i}-(4-i)\rho_i,\qquad
 M_i=[p^{-2}Y_2]_i+(4-i)B_i+\binom{4-i}{2}\rho_i .
$$
The lower rows give $(M_0,\ldots,M_4)=(18,-1725,271979,923075,1849618)$. In the last two rows the proposed hull calculation uses the following geometric assertions.

* For the reflexive part with second Chern number two, duality with the twist by one ends the stripped range at four. Here $\chi(G(-1))=\chi(G)-4$. The remaining hull with a curve defect is $T=\mathrm{coker}(\mathcal O(-1)\to\mathcal O^3)$ with second Chern number one. The quotient is a pure degree-one sheaf of characteristic $k=i-1$.
* On a graph the restriction is $\mathcal O\oplus\mathcal O(1)$. Counting the maps and the one possible vertex defect gives $k+(k-1)+(k-1)+(k-2)$. On a genus-two pencil the restriction has two free summands and one point at the vertex. The corresponding expression is $2k+2(k-2)$. The last correction uses the nonsplit local extension of the dual quotient by the vertex point. In coordinates with pencil $x=y=0$ the local kernel contains the ideal $(x,y^2,yz)$ after elimination. A quotient retaining the point forces vanishing at the vertex in the restricted dual. The equality of these two expressions permits use of the combined degree-one Euler number $P$.

Consequently $M_i=(4k-4)P$ at $i=5,6$. Restoring the two point factors reproduces the previous check $Y_2(5)=1103447251$ and gives $Y_2(6)=31479377418135$. The assumed list of hulls and the local weight at a singular vertex are points to verify independently.

## The negative rank-three row

Compare three-planes of sections on the degree-two sheaf of characteristic four with single sections. A four-space has equal Euler counts for these choices. For an unequal degree-one pair write $\chi(A)=s\le1$, $\chi(T)=b=4-s\ge3$, $\alpha=\dim\operatorname{Ext}^1(T,A)$ and $u=\dim\operatorname{Hom}(A,T)$. The opposite extension dimension is $\alpha+u$ in this normalization. If $h^0(A)=1$, excluding the bad single line in one order and the inadmissible three-plane in the other gives the residue of $(Q^\alpha-Q^{b+\alpha})/(Q-1)$, namely $-b$. If $h^0(A)=0$ there is no such term. Equal pairs of characteristic two have equal exclusions. Thus the first correction is $-\sum_{i=0}^2 P_{1,i}P_{1,6-i}$.

The exceptional case is the canonical sheaf $K$ of a pencil, with characteristic one and two sections. Put $[a]=1+Q+\cdots+Q^{a-1}$. The split flag gives $([2]-[3])/(Q-1)$. The opposite order contributes $Q^\alpha([3]Q^4-[2]Q^3)/(Q-1)$ by choosing the line and lifting the two remaining sections. Here we use the condition that five sections force a quotient $K$ and a split extension in the low-subobject case. The sum has finite part $6+\alpha$. The full pencil lift in the negative presentation adds $3-\alpha$. Hence the weight is 9 in place of the $-6$ already subtracted in the product. There are $3P$ such pairs. Together
$$
 V=P_{2,7}-\sum_{i=0}^2P_{1,i}P_{1,6-i}+15\cdot3P=58053910400.
$$

Finally $Y_1=3a+3b+c=1799632130525074$ and $Y_{-1}=b+3c+3d=5148510516417342$. Adding the earlier ordinary contributions gives $W_{4,8}=26672061598659325$ and $W_{5,10}=5118487529929262$. Both are checked against period data after the geometric run.
