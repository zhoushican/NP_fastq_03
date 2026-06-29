## SCENIC workflow

![image-20230331232812024](scenic_tutorial.assets\image-20230331232812024.png)



```mermaid
graph TD

A1[Count matrix for GRN] --GENIE3/grnboost--> B[TF-target 表达相关性]
A2[Count matrix for AUCell] 
B --RcisTarget--> C[TF-target: regulon]
D[cisTarget DB: motif2TFs] --RcisTarget--> C
E[cisTarget DB: gene rank by motif] --RcisTarget--> C
C --AUCell--> F[regulon activity score, RAS matrix]
A2 --AUCell --> F
F ----> G[下游分析]
```





### 参考文件

`pySCENIC = 0.12.1`

- `motif ranking tracks (mc_v10_clust)`: https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/ (**RECOMMENDED**)

- `motif2tf-v10` https://resources.aertslab.org/cistarget/motif2tf/



```bash
# motif ranking tracks
https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather 

https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

# motif annotation
https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl

# TF list
https://resources.aertslab.org/cistarget/tf_lists/allTFs_hg38.txt
```



## 算法复杂度

- step1: grnboost：~nlog(n) (n cells) x genes

- step2: **cisTarget**：~pq (p: number of gene modules, q: number of motif ranking tracks)
  - motif ranking tracks：~number of genes/features

- aucell step: ~n (n cells)



## SCENIC的局限

1. 算法的随机性（GENIE3/grnboost）。固定seed，multiple runs
2. mRNA表达量没有变化的转录因子（翻译调控、蛋白修饰、细胞质-细胞核定位的改变），例如核激素受体
3. TF with unknown motif。ChIP-seq tracks
2. 转录负调控




## FAQs

- 我在运行SCENIC/pySCENIC的时候出现了xxx报错。

- 我有一个感兴趣的TF，我想知道它的下游是什么。

- 我有一个感兴趣的基因，我想知道它的上游TF是什么。

- 如何构建特定物种的cisTarget database？

  https://github.com/aertslab/create_cisTarget_databases

- 如何克服SCENIC算法的随机性？multiple runs - consensus results

- 容器化技术

  https://pyscenic.readthedocs.io/en/latest/installation.html#singularity-apptainer

- ...



## 参考文献

1. [Inferring Regulatory Networks from Expression Data Using Tree-Based Methods. *PLoS ONE* (2010)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0012776)

   GENIE3，利用随机森林算法通过表达数据建立基因表达相关性网络。

2. [i-cisTarget: an integrative genomics method for the prediction of regulatory features and *cis*-regulatory modules. *Nucleic Acids Research* (2012)](https://doi.org/10.1093/nar/gks543)

   这篇文章将gene-set or a list of genomic loci和特定的基因组特征（组蛋白结合信号，motif信号）建立起了联系。（果蝇）

3. [iRegulon: From a Gene List to a Gene Regulatory Network Using Large Motif and Track Collections. *PLoS Comput Biol* (2014)](https://doi.org/10.1371/journal.pcbi.1003731)

   这篇文章建立了motif2TFs数据库，用于将i-cisTarget富集出来motif和特定的转录因子结合起来。

4. [i-cisTarget 2015 update: generalized cis-regulatory enrichment analysis in human, mouse and fly. *Nucleic Acids Research* (2015)](https://doi.org/10.1093/nar/gkv395)

   将`i-cisTarget`和`iRegulon`的想法拓展到人、鼠、果蝇三个物种之中，更新了相关的参考数据。

5. [SCENIC: single-cell regulatory network inference and clustering. *Nat Methods* (2017).](https://www.nature.com/articles/nmeth.4463)

   开发了AUCell算法用于给regulon打分，通过regulon activity score matrix作为input用于后续的单细胞转录组分析。

   上述算法在scRNA-seq中的一个综合应用。

6. [Revealing the Critical Regulators of Cell Identity in the Mouse Cell Atlas. *Cell Reports* (2018)](https://doi.org/10.1016/j.celrep.2018.10.045)

   SCENIC算法最经典的数据挖掘的文章之一。形成了很多SCENIC下游分析范式（例如Regulon specificity score, RSS），有些被SCENIC作者采纳，写入官方文档中。

7. [A scalable SCENIC workflow for single-cell gene regulatory network analysis. *Nature Protocols* (2020)](https://www.nature.com/articles/s41596-020-0336-2)

   发布pySCENIC，对SCENIC的计算流程进行优化。例如，

   （1）在相关性网络构建的过程中，使用grnboost取代了GENIE3。

   （2）在prune TF-target modules的时候，使用leading edge来决定cut.off（SCENIC中使用了一个人为的cut.off)。

   ​          pySCENIC - [aertslab/ctxcore]([aertslab/ctxcore: Core functions for pycisTarget and the SCENIC tool suite (github.com)](https://github.com/aertslab/ctxcore))

   ​          SCENIC - [aertslab/RcisTarget](https://github.com/aertslab/RcisTarget)

   （3）cisTarget db可选用Epigenomic track-based databases （ENCODE中的ChIP-seq dataset）。TFBS的信息和motif的信息互补

7. [GRNdb: decoding the gene regulatory networks in diverse human and mouse conditions. *Nucleic Acids Research* (2021)](https://doi.org/10.1093/nar/gkaa995)

   NAR database专刊，利用SCENIC算法大规模挖掘了公开的单细胞数据中的TF-target关系。
   
9. [SCENIC+: single-cell multiomic inference of enhancers and gene regulatory networks. *Nature Methods* (2023)](https://www.nature.com/articles/s41592-023-01938-4) 

   （1）Enhancer driven GRN inference，multi-omics

   （2）in silico perturbation

