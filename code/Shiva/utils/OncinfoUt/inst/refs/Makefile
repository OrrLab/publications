## Prepares all required references, indices, etc

SUB_DIRS = human

$(SUB_DIRS)::
	$(MAKE) -C $@ $(MAKECMDGOALS)

all clean: $(SUB_DIRS)
