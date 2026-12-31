# Equality and stability in the Fuchs-van de Graaf inequalities

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0 · 31 December 2026

[Paper (PDF)](paper.pdf) · [TeX source](paper.tex) · [Problem page](https://ghoulrabbit.github.io/fidelity-equality/)

## Equality in the Fuchs–van de Graaf inequalities

Which singular quantum states attain equality in the Fuchs–van de Graaf inequalities?

For the Fuchs–van de Graaf inequalities we prove sharp dimension-independent stability exponents in trace distance. The lower deficit gives exponent 1/2 for general states and 1 for commuting states. At the upper boundary the squared and unsquared deficits give 1/4 and 1/3 respectively. We determine the exact qubit modulus for the squared deficit and classify both equality sets for arbitrary ranks.

The source question concerns extending Theorem 2 in Sections III.B and IV. Chen and Zhu study the related classification of fidelity-optimal measurements. Sections 4 and 5 establish the sharp exponents and give matching low-dimensional examples.

[Liu, Kanitschar, Arqand and Tan (2023)](https://arxiv.org/abs/2210.04874v2) · [Chen and Zhu on optimal measurements](https://arxiv.org/abs/2511.22487) · [Fuchs and van de Graaf](https://arxiv.org/abs/quant-ph/9712042) · [The constant-overlap lemma](https://ghoulrabbit.github.io/quantum-angle-transport/)

## Fuchs–van de Graaf 不等式的取等条件

任意秩的量子态在什么条件下使 Fuchs–van de Graaf 不等式取等号？

Liu、Kanitschar、Arqand 和 Tan 在定理 2 之后留下了奇异态问题。上界取等时，两态在差算子的正负谱空间上交换对角块的权重，并共享非对角块。下界取等时有一块完全相同，其余两部分正交。上界的平方缺口和普通缺口对应的最佳幂次分别为 1/4 和 1/3。下界的一般态最佳幂次为 1/2，可交换态为 1。第二版还给出二能级系统在上界平方缺口下的精确误差公式。

## Version history

[First release, 6 December 2026](https://github.com/GhoulRabbit/fidelity-equality/tree/766bd26c03d270eaa8a82eb39b1a157a88b91f05) · [Version 2.0, 31 December 2026](https://github.com/GhoulRabbit/fidelity-equality/tree/v2.0)

## Verification

The PDF gives the analytic proofs. The verification script tests the upper and lower rounding constructions and the sharpness examples numerically. The proofs are analytic. [Script](verify.py) · [Recorded output](verification.txt).

PDF SHA-256 bf64ed61346673f35d9b63af322d2a0f5611758242d1749587913b59f863f781.

## Acknowledgment

I proposed applying paired ensembles to published problems and pursuing sharper results. Astra, an AI assistant from OpenAI, developed the proofs and sharpness examples and assisted with the numerical checks and writing.

## Citation

Zirun Nie. Equality and stability in the Fuchs-van de Graaf inequalities. Preprint, version 2.0, 31 December 2026. https://ghoulrabbit.github.io/fidelity-equality/
