# NHANES source files

This analysis uses public CDC files only. Download them with:

```r
Rscript R/01_download_nhanes.R
```

Files are stored in `data/raw/` and are not committed to git.

| File | Cycle | URL |
| --- | --- | --- |
| PFAS_I.xpt | 2015-2016 | <https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/PFAS_I.xpt> |
| DEMO_I.xpt | 2015-2016 | <https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/DEMO_I.xpt> |
| BMX_I.xpt | 2015-2016 | <https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/BMX_I.xpt> |
| PFAS_J.xpt | 2017-2018 | <https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/PFAS_J.xpt> |
| DEMO_J.xpt | 2017-2018 | <https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DEMO_J.xpt> |
| BMX_J.xpt | 2017-2018 | <https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/BMX_J.xpt> |
| PFAS_L.xpt | 2021-2023 | <https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/PFAS_L.xpt> |
| DEMO_L.xpt | 2021-2023 | <https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/DEMO_L.xpt> |
| BMX_L.xpt | 2021-2023 | <https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BMX_L.xpt> |

SHA-256 hashes of the files used in this analysis:

```text
9300a168ed718bbcc3a002fc5a0d7ba0d141b3a134576f70d3fcd3ae9c6feb17  PFAS_I.xpt
bd2460dc1916fc80b41bef9ac7cdd367f04f25158ec1736706663886b3e4e6b3  PFAS_J.xpt
09da681257acc571519f823794ca382d53e2d5f044ae97181d52db23a15bf576  PFAS_L.xpt
c9297c6c37ae8f78f29be9568fa2a03cf3b112616a39afee04030fc775a66a0d  DEMO_I.xpt
d31da84e14212b4e58e8340598a5b8e2144fac83333563e966eb1b332e4141d6  BMX_I.xpt
c0b46e0345ea19404928656277c8b0d10b0cca348a9b2fe4fc3c67e8b7ee73ec  DEMO_J.xpt
8d675e42d8826ac98714b2c3dd4c5138a5e353fb4424f7eff5e6db4a01ce838a  BMX_J.xpt
ca4374a158b493b8b0163e1388da21d57a18d1b9cecff2aa4e2fa2bec494fe23  DEMO_L.xpt
44440c416d9ad709e8b1708a5975378ab4d5b18edc39eb5015c2ae7186500170  BMX_L.xpt
```

A total PFOA or total PFOS result is below the LOD only when both isomers
are below the LOD. CDC fills a below-LOD isomer at LOD/sqrt(2).
