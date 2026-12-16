from classes import dct
import math


def beta():
    c = list(map(int, dct["basis"][5]["coords"][:4]))
    return [math.prod(c) // y for y in c]
