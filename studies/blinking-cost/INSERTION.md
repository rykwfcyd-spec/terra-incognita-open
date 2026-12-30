# 四状態で三状態環を確実に下回る一つの式

[本問](PROOF.md)の反証部分。全域での四状態の優位と相を挿入する方法は [Evidence Press の先行原稿](https://evidencepress.org/releases/hidden-architecture-exact-signal/) にある。ここでは次の一組の率を直接検算し、改善幅も下から評価する。

## 率と全分布

$`a=1+b,\ d=1-b,\ h=ad=1-b^2,\ U=8`$ とし、

```math
 F=a(U+b^2),\qquad G=d(U+b+b^2),\qquad
 m=b^2/192,\quad s=(1-m)/2 .
```

暗状態を $`+,0,-`$ とする。明状態 $`*`$ を率 $`2`$ で出る際の確率は $`p_+=(a-hm)/2,\ p_0=hm,\ p_-=(d-hm)/2`$。明へ戻る率は順に $`d,1,a`$。暗状態間の率は

```math
 Q_{0+}=U,\quad Q_{0-}=U+b,\quad
 Q_{+0}=m F/s,\quad Q_{-0}=mG/s,\qquad
 Q_{+-}=a-mF/(2s),\quad Q_{-+}=d-mG/(2s).
```

対角は明への脱出も含めて定める。$`F+G=2U+b+1-h`$。$`0<m\le1/22`$ の範囲で全率が正である。

$`z=(1,0,-1)^\top`$ とおくと $`Q\mathbf1=-\mathbf1+bz,\ Qz=-b\mathbf1-3z`$、$`p\mathbf1=1,\ pz=b`$。従って $`S(t)=pe^{Qt}\mathbf1`$ は $`S''+4S'+(3+b^2)S=0`$、$`S(0)=1,\ S'(0)=-1+b^2`$ を満たす。これは目標の生存関数そのもの。毎回明でリセットされるので相関まで一致する。$`\mu=(s,m,s)`$ は $`\mu Q=-p`$ を満たす。$`\mathbf1,z`$ と状態 $`0`$ の指示列を掛ければ三成分を確認できる。

## 改善幅の保証

$`m`$ を動かし他のパラメータは上記のままとする。無向辺の寄与を $`J(x,y)=(x-y)\log(x/y)`$ とすると一滞在あたりの費用は

```math
\begin{aligned}
 C(m)={}&J((a-hm)/2,ds)+J((d-hm)/2,as)+m J(h,1)\\
        &+J(as-mF/2,ds-mG/2)+m J(F,U)+m J(G,U+b).
\end{aligned}
```

$`L=\log(a/d)`$ と書く。$`C(0)=3bL`$。微分すると

```math
 C'(0)=\left(-2b-\frac{F-G}{2}\right)L
 +2b^2+(h-1)\log h+b(G/d-F/a)+J(F,U)+J(G,U+b).
```

$`W_r(x)=(r(1+x)-1)\log(1+x)-(r-1)x`$ とおく。$`F,G`$ を代入し $`\log a,\log d`$ の項をまとめると

```math
 C'(0)=-\tfrac32 bL+3b^2-\tfrac12 b^2\log h
       +U W_a(b^2/U)+(U+b) W_d(b^2/(U+b)).
```

最初の三項を $`b^2`$ で割れば

```math
 \sum_{n\ge1}\left(\frac1{2n}-\frac3{2n+1}\right)b^{2n}
 \le -b^2/2.
```

$`W_r(0)=W'_r(0)=0`$、$`x\ge0`$ で $`W_r''(x)=r/(1+x)+1/(1+x)^2\le r+1`$。残る二項の和は $`2b^4/U`$ 以下。ゆえに $`C'(0)\le-b^4/4`$。

一次の符号だけで終わらせず、指定した $`m`$ まで一様に押さえる。非線形な三項はそれぞれ $`x=x_0(1-Pm),\ y=y_0(1-Rm)`$ の形で、$`x_0+y_0=1`$、$`P,R\le11,\ |P-R|=b`$。従って $`0\le m\le1/22`$ では

```math
 \frac{d^2}{dm^2}J(x,y)=
 (x+y)\frac{(P-R)^2}{(1-Pm)^2(1-Rm)^2}\le16b^2.
```

三項を合わせ $`C(m)-C(0)\le-mb^4/4+24b^2m^2`$。$`m=b^2/192`$ で

```math
 C(m)\le3bL-b^6/1536,\qquad
 \sigma(m)\le2bL-b^6/2304.
```

この率の選択に数値最適化や $`b`$ ごとの探索は要らない。改善量の評価自体が最良という主張はしない。
