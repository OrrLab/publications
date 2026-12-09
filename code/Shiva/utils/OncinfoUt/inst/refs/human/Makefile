## Prepares all required references, indices, etc for human

SUB_DIRS = GRCh37 GRCh38 IlluminaCluster

$(SUB_DIRS)::
	$(MAKE) -C $@ $(MAKECMDGOALS)

all clean: $(SUB_DIRS)
