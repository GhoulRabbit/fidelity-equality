# Equality and stability in the Fuchs-van de Graaf inequalities

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0 · 6 December 2026

[Paper (PDF)](paper.pdf) · [TeX source](paper.tex) · [Problem page](https://ghoulrabbit.github.io/fidelity-equality/)

## Equality in the Fuchs–van de Graaf inequalities

Which singular quantum states attain equality in the Fuchs–van de Graaf inequalities?

At intermediate trace distance, the upper equality pairs have a two-block normal form on the positive and negative spectral spaces of the state difference. Lower equality pairs share an identical block and have orthogonal remainders. The classification covers arbitrary ranks on separable Hilbert spaces. A dimension-independent rounding bound also treats near equality.

The source question concerns extending Theorem 2 in Sections III.B and IV. Chen and Zhu study the related classification of fidelity-optimal measurements. The paper gives state-pair tests and a quantitative estimate.

[Liu, Kanitschar, Arqand and Tan (2023)](https://arxiv.org/abs/2210.04874v2) · [Chen and Zhu on optimal measurements](https://arxiv.org/abs/2511.22487) · [Fuchs and van de Graaf](https://arxiv.org/abs/quant-ph/9712042) · [The constant-overlap lemma](https://ghoulrabbit.github.io/quantum-angle-transport/)

## Fuchs–van de Graaf 不等式的取等条件

任意秩的量子态在什么条件下使 Fuchs–van de Graaf 不等式取等号？

Liu、Kanitschar、Arqand 和 Tan 在定理 2 之后留下了奇异态问题。上界取等时，两态在差算子的正负谱空间上交换对角块的权重，并共享非对角块。下界取等时有一块完全相同，其余两部分正交。论文另给出接近上界时到精确等号态对的距离估计。

## Verification

The PDF gives the analytic proofs. The verification script checks finite examples. Lean formalization and external peer review are pending. [Script](verify.py) · [Recorded output](verification.txt).

PDF SHA-256 fc46115dceea911f89ffb10bdbb55b4d93565049da3b248b226146116f219360.

## Acknowledgment

I proposed reusing the paired-ensemble approach on published open questions. Astra, an AI assistant from OpenAI, derived the block test and the rounding argument, and assisted in writing and checking the proofs.

## Citation

Zirun Nie. Equality and stability in the Fuchs-van de Graaf inequalities. Preprint, version 1.0, 6 December 2026. https://ghoulrabbit.github.io/fidelity-equality/
