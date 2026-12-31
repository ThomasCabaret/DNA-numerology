# Sources and provenance

- V. I. shCherbak and M. A. Makukov (2013), [The “Wow! signal” of the terrestrial genetic code](https://doi.org/10.1016/j.icarus.2013.02.017). [Open manuscript](https://arxiv.org/abs/1303.6739). The local reading copy is excluded from Git.
- M. A. Makukov and V. I. shCherbak (2017), [SETI in vivo](https://doi.org/10.1017/S1473550417000210). [Statistical appendix](https://arxiv.org/pdf/1707.03382#page=14).
- [NCBI genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi), [Geyer and Madany Mamlouk (2018)](https://doi.org/10.7717/peerj.4825), [Shcherbak (1989)](https://doi.org/10.1007/BF02388896) and [Meyer et al. (1991)](https://pubmed.ncbi.nlm.nih.gov/1902568/).

## Original generator

[GenCodeGenerator.tar.bz2](GenCodeGenerator.tar.bz2) is the original [SourceForge download](https://sourceforge.net/projects/gencodegenerator/files/) dated 6 June 2017. The author, Max Makukov, identifies the code as public domain in the [original README](source2017/README.txt). [Extracted files](source2017/) are included to make source review and line references convenient.

SHA-256 of the archive

~~~text
a82a5a119a31e04cc0b60e83537b29bad9af374bb7b91374a03bcc855126fbc5
~~~

The [build adapter](../analysis/compile2017.py) verifies this digest before extracting code from the archive. It replaces Qt containers with standard library equivalents and exposes separate switches for two sensitivity checks. The adapted header and executables are generated locally. The archive documents a statistical test. It does not record how the authors found their patterns.
