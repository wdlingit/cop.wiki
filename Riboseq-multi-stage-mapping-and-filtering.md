This is an index page pointing to parts of a complete procedure that we applied to a number of Riboseq read datasets for mapping them to the arabidopsis genome (*). In the procedure, we tried leveraging on existing genome annotation and supports from available RNAseq datasets. Given that reads been adapter clipped by tools like [cutadapt](https://cutadapt.readthedocs.io/en/stable/) and not filtered by rRNA read removal tools like [sortmerna](https://github.com/sortmerna/sortmerna), the procedure used to map our Riboseq read datasets to the arabidopsis genome with mapping ratios more than 90%.

Please note that, in all parts, there might be numbers of perl oneliners been applied. All perl oneliners work as simple scripts and there should be almost no needs to modify them. We used to save them in our process log so that necessary modification can be done without saving a large number of scripts for all different practices of our data processing.

Refer the [environment setting](General-setup) for most of used tools. You may also try our [docker image](https://hub.docker.com/r/wdlin/rackj). Please raise an issue if there is any questions.

0. [Database construction](https://github.com/wdlingit/cop/wiki/Riboseq-multi-stage-mapping-and-filtering,-part-0)
1. [Adapter removal and read multiplexing](https://github.com/wdlingit/cop/wiki/Riboseq-multi-stage-mapping-and-filtering,-part-1)
2. [Multi stage mapping](https://github.com/wdlingit/cop/wiki/Riboseq-multi-stage-mapping-and-filtering,-part-2)
3. [Filtering and read demultiplexing](https://github.com/wdlingit/cop/wiki/Riboseq-multi-stage-mapping-and-filtering,-part-3)
4. [Expression level computation](https://github.com/wdlingit/cop/wiki/Riboseq-multi-stage-mapping-and-filtering,-part-4)

*: PMID: 40133305. Vélez-Bermúdez, I. C., Lin, W. D., Chou, S. J., Chen, A. P., & Schmidt, W. (2025). Transcriptome and translatome comparison of tissues from Arabidopsis thaliana. Scientific data, 12(1), 504. https://doi.org/10.1038/s41597-025-04805-3
