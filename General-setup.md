




### RackJ

Many of them require [rackj](https://rackj.sourceforge.net/), which is available at [here](https://sourceforge.net/projects/rackj/files/0.99a/) (built by java11). Running rackj on SAM/BAM files requires [sam-jdk](https://sourceforge.net/projects/picard/files/sam-jdk/) (used to use ver 1.89).

In case you like to compile it from the source, you need to download the source from its current repository, edit `build.in.xml` (copied from `build.in.xml.EXAMPLE`), and build it using `ant`.

	wdlin@HPC3:~/Temp$ svn checkout https://svn.code.sf.net/p/rackj/code/tags/trunk rackj

	wdlin@HPC3:~/Temp/rackj$ cat build.in.xml
	<?xml version="1.0" encoding="UTF-8"?>
	<project basedir="." name="setting">
			<!--MUST modify the following lines-->
			<property name="picardJAR" value="/home/wdlin/Tools/sam-1.89.jar"/>
	</project>

	wdlin@HPC3:~/Temp/rackj$ ant

It would be better to include the path to rackj scripts into `PATH` environment variable.

	PATH="/home/wdlin/Project1/rackJ/scripts:$PATH"
