all: sch sch_ufm sch_sd sch_dd

GENCODE = \
-gencode=arch=compute_61,code=sm_61 -gencode=arch=compute_61,code=compute_61 \
-gencode=arch=compute_70,code=sm_70 -gencode=arch=compute_70,code=compute_70 \
-gencode=arch=compute_75,code=sm_75 -gencode=arch=compute_75,code=compute_75 \
-gencode=arch=compute_86,code=sm_86 -gencode=arch=compute_86,code=compute_86

NVCCFLAG = $(GENCODE) -lcudart -lcublas -lpthread

DEPS = sch.cu EXPECT.cu constant.cu func.cu potential.cu FDM.cu write.cu PHI_SOR.cu Makefile \
       timer.c restart.c

sch: $(DEPS)
	nvcc -O3 -Xcompiler -Wall -o sch sch.cu $(NVCCFLAG)

sch_ufm: $(DEPS)
	nvcc -O3 -Xcompiler -Wall -o sch_ufm sch.cu $(NVCCFLAG) -D_UFM_

sch_sd: $(DEPS)
	nvcc -O3 -Xcompiler -Wall -o sch_sd sch.cu $(NVCCFLAG) -DStaticDebye

sch_dd: $(DEPS)
	nvcc -O3 -Xcompiler -Wall -o sch_dd sch.cu $(NVCCFLAG) -DDynamicDebye

clean:
	rm -f sch sch_ufm sch_sd sch_dd
