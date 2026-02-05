CC = gcc
CFLAGS = -Wall -O3 -g -I/opt/homebrew/include
LIBS = -L/opt/homebrew/lib -lfftw3 -lm

# List of source files
SRCS = main.c beam.c collision.c tests.c
# List of object files (automatically generated from SRCS)
OBJS = $(SRCS:.c=.o)
# Name of the executable
TARGET = simulation

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $(TARGET) $(OBJS) $(LIBS)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET)