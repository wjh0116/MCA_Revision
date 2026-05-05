
all:
	g++ -O3 -std=c++17 -o algo algo.cpp sfmt/SFMT.c

clean:
	rm algo