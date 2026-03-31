# Makefile — ising_parallel
# Requires: libsdl2-dev, libsdl2-ttf-dev
#
# Targets:
#   make          — optimised build (default)
#   make debug    — asan/ubsan/tsan, no optimisation
#   make profile  — gprof instrumentation
#   make clean

CC      := gcc
TARGET  := ising_parallel
SRC     := ising_parallel.c

SDL_CFLAGS  := $(shell sdl2-config --cflags)
SDL_LIBS    := $(shell sdl2-config --libs)
TTF_CFLAGS  := $(shell pkg-config --cflags SDL2_ttf 2>/dev/null)
TTF_LIBS    := $(shell pkg-config --libs   SDL2_ttf 2>/dev/null || echo "-lSDL2_ttf")

CFLAGS_COMMON := -std=c17 -Wall -Wextra -Wno-unused-parameter \
                 -Wshadow -Wstrict-prototypes \
                 $(SDL_CFLAGS) $(TTF_CFLAGS)

LIBS := $(SDL_LIBS) $(TTF_LIBS) -lpthread -lm

# ── release ────────────────────────────────────────────────────────────────
CFLAGS_REL := $(CFLAGS_COMMON) -O3 -march=native -DNDEBUG \
              -fno-plt -funroll-loops

# ── debug ──────────────────────────────────────────────────────────────────
CFLAGS_DBG := $(CFLAGS_COMMON) -O0 -g3 \
              -fsanitize=address,undefined \
              -fno-omit-frame-pointer
# Note: TSan conflicts with ASan; use a separate target if you need it:
#   make tsan

# ── tsan (thread sanitiser, no asan) ──────────────────────────────────────
CFLAGS_TSAN := $(CFLAGS_COMMON) -O1 -g3 \
               -fsanitize=thread \
               -fno-omit-frame-pointer

# ── profile ────────────────────────────────────────────────────────────────
CFLAGS_PROF := $(CFLAGS_COMMON) -O2 -pg -g

.PHONY: all debug tsan profile clean

all: $(TARGET)

$(TARGET): $(SRC)
	$(CC) $(CFLAGS_REL) $< -o $@ $(LIBS)
	@echo "built $@ (release)"

debug: $(SRC)
	$(CC) $(CFLAGS_DBG) $< -o $(TARGET)_debug $(LIBS)
	@echo "built $(TARGET)_debug (asan+ubsan)"

tsan: $(SRC)
	$(CC) $(CFLAGS_TSAN) $< -o $(TARGET)_tsan $(LIBS)
	@echo "built $(TARGET)_tsan (tsan)"
	@echo "run: ./$(TARGET)_tsan"

profile: $(SRC)
	$(CC) $(CFLAGS_PROF) $< -o $(TARGET)_prof $(LIBS)
	@echo "built $(TARGET)_prof (gprof)"
	@echo "run: ./$(TARGET)_prof && gprof $(TARGET)_prof gmon.out | less"

clean:
	rm -f $(TARGET) $(TARGET)_debug $(TARGET)_tsan $(TARGET)_prof gmon.out
