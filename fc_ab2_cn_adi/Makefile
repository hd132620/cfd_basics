# Makefile
CC = gcc
CFLAGS = -Wall -O2
TARGET = main

SOURCES = main.c setting.c navier_stokes.c poisson.c
OBJECTS = $(SOURCES:.c=.o)

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CC) $(CFLAGS) -o $(TARGET) $(OBJECTS) -lm

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# setting.h와 navier_stokes.h는 서로를 include하므로 모든 오브젝트가 둘 다에 의존한다
$(OBJECTS): setting.h navier_stokes.h
navier_stokes.o poisson.o: poisson.h

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET) $(OBJECTS)
