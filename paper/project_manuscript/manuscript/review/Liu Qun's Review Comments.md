- [x] 讨论的问题有点小，可能不怎么适合JRS，建议稍微低一点的期刊

> [!response]
> 初步计划投 JQSRT，后面跟刘老师讨论后敲定

- [x] 整个引言部分写的比较简单，是不是这个多普勒频移是别人没做过的。感觉这部分相关进展的描述不够充分，别人都分析了什么，误差影响大概是多少。也好让人对你的结果有个概念，不然1.87%的误差看起来好像是可以忽略的，影响很小
      @"The retrieval of DIAL is highly dependent on the differential absorption cross section Δ_σ_ between the online (strong-absorption) and offline (weak-absorption) wavelengths, and is therefore extremely sensitive to the frequency stability, linewidth, and spectral purity of the emitted laser wavelengths..."

> [!note] Response
> Introduction 整体修改，目前大逻辑为：
> > 1. 水汽探测的重要性、水汽探测的高垂直分辨率和高精度需求、传统被动等方法的局限性、H<sub>2</sub>O DIAL 的优势
> > 2. H2O DIAL的研究进展、主要的误差来源及大小（包含激光中心频率偏移及瑞利多普勒展宽）
> > 3. 平台移动导致的多普勒频移的研究进展、本文的主要贡献：首次定量评估由平台运动导致的 H2O DIAL 反演廓线的高度依赖偏差

- [x] 这个参数选择看起来也很主观，得阐述理由，给出具体是参考哪里来的
      @"...Taking a representative ~823 nm DIAL design as an example, we sweep typical airborne scenarios (_v_ = 50–250 m s-1, _α_ = 0.5°–5°) and near-Earth orbit space scenarios (_v_ ≈ 7 km s-1, _θ_ = 0.01–0.2 mrad) and examine the impact of RD broadening on the error magnitude...."

> [!note] Response
> 修改 Introduction，并增加参考文献：
> > 1. Barton-Grimley RA, Nehrir AR. Sensitivity analysis of space-based water vapor differential absorption lidar at 823 nm. Front Remote Sens. 2024;5:1404877.
> > 2. Cao X, Zhang L, Zhang X, Yang S, Deng Z, Zhang X, Jiang Y. Study on the impact of the Doppler shift for CO₂ lidar remote sensing. Remote Sens. 2022;14(18):4620.

- [x] 不要放附录，不是大论文东西就放正文就行，审稿人很少看附录的，而且这篇里面图也没有很多，再增加点不是啥大问题

> [!note] Response
> 已将补充材料中关键图表及讨论并入到正文中

- [x] 这部分是不是应该先讲？然后再分块介绍输入和处理的过程
      @"Figure 3 summarizes the numerical workflow used in this study. Platform-motion parameters, DIAL wavelength settings, the standard atmospheric profile, and the HITRAN-based H2O cross-section LUT are treated as independent inputs. The platform-Doppler module first converts velocity and pointing geometry into an equivalent frequency shift Δν, while the cross-section module extracts the nominal and shifted online/offline cross sections at the atmospheric pressure and temperature of each altitude layer. The Rayleigh–Doppler treatment described in the next subsection is used as the default effective-cross-section model, with the single-frequency case retained only for sensitivity comparison."

> [!note] Response
> 已修改

- [x] Figure 4 子图加 (a)(b)

> [!note] Response
> 已修改

- [x] Table 1 没法体现频移的单位是啥

> [!note] Response
> 已修改

- [x] 讨论部分分的小点有点多，有些可以合并到结果或者结论部分(比如局限和未来工作)。

> [!note] Response
> 已修改，将部分内容移动到了Results，删除了重复的内容，目前讨论分成三部分：Error Mechanism and Applicability、Implications for Airborne and Spaceborne DIAL、Limitations and Future Work

- [x] *f*<sub>R</sub>前面没有出现，需要解释下是什么意思

> [!note] Response
> 在 Methods 的 Rayleigh–Doppler Broadening of the Backscattered Spectrum 小节中补充 *f*<sub>R</sub> 的定义

- [x] 另外给的是相对误差，我看水汽有的是给绝对误差，就是我不大了解这个1.8%算大还是算小，分析下来到底是影响大不大。百分之零点几误差似乎是可以忽略的

> [!note] Response
> 做了如下修改：
> 1. Introduction 中增加了其他论文对 DIAL 反演误差的评估结果，便于对比判断多普勒频移误差大小
> 2. 机载场景段落补充了典型高度下绝对误差的换算； “global_6km_doppler_error_annual_rd”换成了绝对误差的全球分布
> 3. 讨论补充了 绝对误差 的讨论
