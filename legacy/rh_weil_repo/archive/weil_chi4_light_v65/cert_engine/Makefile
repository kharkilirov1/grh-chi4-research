CC = gcc
CFLAGS = -O3 -Wall -Wextra -Wno-unused-result
LDFLAGS = -lgmp

all: iv residual_iv displacement_iv

iv: iv.c
	$(CC) $(CFLAGS) -o iv iv.c $(LDFLAGS)

clean:
	rm -f iv residual_iv displacement_iv

residual_iv: residual_iv.c iv.c
	$(CC) $(CFLAGS) -o residual_iv residual_iv.c $(LDFLAGS)

displacement_iv: displacement_iv.c residual_iv.c iv.c rank4_conv.h rank4_far.h
	$(CC) $(CFLAGS) -o displacement_iv displacement_iv.c $(LDFLAGS)
