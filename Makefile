CC        := gcc
STD_FLAGS := -std=c11 -Wall -Wextra -Wstrict-prototypes -Wshadow -Wformat=2
OPT_FLAGS := -O3 -march=native -mtune=native -fopenmp
DBG_FLAGS := -g -O1 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer
CPPFLAGS  := -Iinclude
DEP_FLAGS := -MMD -MP

ifeq ($(NO_X11),1)
  CPPFLAGS += -DNO_X11
  LDFLAGS  := -Llib -llce -lm
else
  LDFLAGS  := -Llib -llce -L/usr/X11R6/lib -lX11 -lm
endif

BUILD_DIR := build
DBG_DIR   := build/debug

CORE_SRCS := src/config.c src/init.c src/pbc.c src/potentials.c \
             src/forces.c src/integrator.c src/protocol.c src/display.c
SIM_SRCS  := src/main.c $(CORE_SRCS)

SIM_OBJS  := $(patsubst src/%.c,$(BUILD_DIR)/%.o,$(SIM_SRCS))
SIM_DEPS  := $(SIM_OBJS:.o=.d)

DBG_OBJS  := $(patsubst src/%.c,$(DBG_DIR)/%.o,$(SIM_SRCS))
DBG_DEPS  := $(DBG_OBJS:.o=.d)

CORE_OBJS := $(patsubst src/%.c,$(BUILD_DIR)/%.o,$(CORE_SRCS))

PROGRAM   := polsys
ANALYSIS  := analysis
DBG_BIN   := polsysdbg
UNIT_BIN  := $(BUILD_DIR)/test_unit

.PHONY: all debug test clean fclean re

all: $(PROGRAM) $(ANALYSIS)

$(BUILD_DIR):
	@mkdir -p $(BUILD_DIR)

$(DBG_DIR):
	@mkdir -p $(DBG_DIR)

$(BUILD_DIR)/%.o: src/%.c | $(BUILD_DIR)
	$(CC) $(STD_FLAGS) $(OPT_FLAGS) $(CPPFLAGS) $(DEP_FLAGS) -c $< -o $@

$(DBG_DIR)/%.o: src/%.c | $(DBG_DIR)
	$(CC) $(STD_FLAGS) $(DBG_FLAGS) $(CPPFLAGS) $(DEP_FLAGS) -c $< -o $@

$(PROGRAM): $(SIM_OBJS)
	$(CC) $(STD_FLAGS) $(OPT_FLAGS) -o $@ $(SIM_OBJS) $(LDFLAGS)

$(ANALYSIS): src/analysis.c
	$(CC) $(STD_FLAGS) $(OPT_FLAGS) $(CPPFLAGS) -o $@ $< -lm

debug: $(DBG_OBJS)
	$(CC) $(STD_FLAGS) $(DBG_FLAGS) -o $(DBG_BIN) $(DBG_OBJS) $(LDFLAGS)

$(UNIT_BIN): tests/test_unit.c $(CORE_OBJS) | $(BUILD_DIR)
	$(CC) $(STD_FLAGS) $(OPT_FLAGS) $(CPPFLAGS) -o $@ $< $(CORE_OBJS) $(LDFLAGS)

test: $(PROGRAM) $(ANALYSIS) $(UNIT_BIN)
	./$(UNIT_BIN)
	python3 tests/test_analysis.py
	python3 tests/test_regression.py

clean:
	rm -rf $(BUILD_DIR) $(DBG_BIN)

fclean: clean
	rm -f $(PROGRAM) $(ANALYSIS)

re: fclean all

-include $(SIM_DEPS) $(DBG_DEPS)
