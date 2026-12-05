CC=gcc
CFLAGS=-Wall -pedantic -ansi -O2
INCDIR=MODULE_IMAGE/include
LIBDIR=MODULE_IMAGE
SRCDIR=src
OBJDIR=obj
BINDIR=bin

SRCS=$(SRCDIR)/moments.c $(SRCDIR)/RAG.c $(SRCDIR)/merge.c $(SRCDIR)/main.c
OBJS=$(OBJDIR)/moments.o $(OBJDIR)/RAG.o $(OBJDIR)/merge.o $(OBJDIR)/main.o

TARGET=$(BINDIR)/segment

all: $(TARGET)

$(TARGET): $(OBJS) $(LIBDIR)/libimage.a
	@mkdir -p $(BINDIR)
	$(CC) $(CFLAGS) -o $@ $(OBJS) -L$(LIBDIR) -limage -lm

$(OBJDIR)/%.o: $(SRCDIR)/%.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -I$(SRCDIR) -c $< -o $@

$(LIBDIR)/libimage.a:
	$(MAKE) -C $(LIBDIR)

clean:
	rm -rf $(OBJDIR) $(BINDIR)

.PHONY: all clean
