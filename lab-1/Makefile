CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -I.
LDFLAGS = -lm

SRCDIR = src
TESTDIR = tests
DATADIR = data

SRCS = $(SRCDIR)/significant_digits.c \
       $(SRCDIR)/lagrange.c \
       $(SRCDIR)/newton.c \
       $(SRCDIR)/cubic_spline.c \
       $(SRCDIR)/linear_fit.c \
       $(SRCDIR)/adaptive_trapezoidal.c \
       $(SRCDIR)/romberg.c

MAIN_OBJ = main.o
SRC_OBJS = $(SRCS:.c=.o)

# 主程序
TARGET = lab1

# 测试程序
TEST_TARGET = test_all
TEST_SRC = $(TESTDIR)/test_all.c
TEST_OBJ = test_all.o

.PHONY: all clean test run rebuild

all: $(TARGET)

$(TARGET): $(MAIN_OBJ) $(SRC_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

$(SRCDIR)/%.o: $(SRCDIR)/%.c
	$(CC) $(CFLAGS) -c -o $@ $<

test: $(TEST_TARGET)
	./$(TEST_TARGET)

$(TEST_TARGET): $(TEST_OBJ) $(SRC_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

$(TEST_OBJ): $(TEST_SRC)
	$(CC) $(CFLAGS) -I. -c -o $@ $<

run: $(TARGET)
	./$(TARGET) --all

rebuild: clean all

clean:
	rm -f $(TARGET) $(TEST_TARGET) $(MAIN_OBJ) $(SRC_OBJS) $(TEST_OBJ)
	rm -rf $(TARGET).dSYM $(TEST_TARGET).dSYM
