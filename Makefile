# Makefile for DNAMIXTURE
# Compiler and flags
CC = gcc
CFLAGS = -Wall -O2
DEBUG_FLAGS = -g -Wall
LDLIBS = -lm

# Target executable
TARGET = DNAMIXTURE

# Source files
SOURCES = dnamixture.c json_parser.c neldermead.c direct_input.c
HEADERS = json_parser.h neldermead.h direct_input.h

# htslib (for --bam and compressed VCFs): found with pkg-config, or set
# HTSLIB_DIR=<prefix>; NOHTS=1 builds without it (--mpileup and plain VCFs)
ifeq ($(NOHTS),)
ifneq ($(HTSLIB_DIR),)
HTS_CFLAGS = -I$(HTSLIB_DIR)/include -DHAVE_HTSLIB
HTS_LIBS = -L$(HTSLIB_DIR)/lib -Wl,-rpath,$(HTSLIB_DIR)/lib -lhts
else ifeq ($(shell pkg-config --exists htslib 2>/dev/null && echo yes),yes)
HTS_CFLAGS = $(shell pkg-config --cflags htslib) -DHAVE_HTSLIB
HTS_LIBS = $(shell pkg-config --libs htslib)
endif
endif

# Object files
OBJECTS = $(SOURCES:.c=.o)

# Default target
all: $(TARGET)

# Link object files to create executable
$(TARGET): $(OBJECTS)
	$(CC) $(OBJECTS) -o $(TARGET) $(CFLAGS) $(LDLIBS) $(HTS_LIBS)

# Compile source files to object files
%.o: %.c $(HEADERS)
	$(CC) $(CFLAGS) $(HTS_CFLAGS) -c $< -o $@

# Debug build
debug: CFLAGS = $(DEBUG_FLAGS)
debug: clean $(TARGET)

# Clean build artifacts
clean:
	rm -f $(OBJECTS) $(TARGET)

# Remove backup files
cleanall: clean
	rm -f *.backup *~

# Install (optional - copies to /usr/local/bin)
install: $(TARGET)
	install -m 755 $(TARGET) /usr/local/bin/

# Uninstall
uninstall:
	rm -f /usr/local/bin/$(TARGET)

# Run the two example mixtures and compare with the expected output
test: $(TARGET)
	sh example/run_test.sh ./$(TARGET)

# Help
help:
	@echo "Forensic DNA Mixture Analysis - Makefile Help"
	@echo ""
	@echo "Available targets:"
	@echo "  make           - Build the program (default)"
	@echo "  make debug     - Build with debug symbols"
	@echo "  make clean     - Remove compiled objects and executable"
	@echo "  make cleanall  - Remove all build artifacts and backups"
	@echo "  make install   - Install to /usr/local/bin (requires sudo)"
	@echo "  make uninstall - Remove from /usr/local/bin (requires sudo)"
	@echo "  make test      - Run the examples and compare with the expected output"
	@echo "  make help      - Show this help message"
	@echo ""
	@echo "Example usage:"
	@echo "  make clean && make"
	@echo "  sudo make install"

.PHONY: all debug clean cleanall install uninstall test help
