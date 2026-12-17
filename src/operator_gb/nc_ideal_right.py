# coding: utf-8
"""
Implementation of noncommutative right ideals in free algebras

AUTHOR:

- Clemens Hofstadler (2023-03-01): initial version

"""

# ****************************************************************************
#                          Copyright (C) 2023
#      Clemens Hofstadler(clemens.hofstadler@jku.at)
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#                  https://www.gnu.org/licenses/
# ****************************************************************************

import itertools

from .free_algebra import MyFreeAlgebra
from .nc_polynomial import NCPolynomial
from .normal_form import interreduce

############################################################################
#  NCIdeal
############################################################################
class NCIdeal_right:
    def __init__(self,gens,order=None):
        
        F = gens[0].parent()
        X = order if order else F.gens()
        A = MyFreeAlgebra(F.base_ring(),X)        
        
        self.__gens = gens
        self.__internal_gens = [f if isinstance(f,NCPolynomial) else A(f) for f in gens]
        self.__parent = A
        self.__GB = None
############################################################################
    def gens(self): return self.__gens
    def parent(self): return self.__parent
    def internal_gens(self): return self.__internal_gens
    def order(self): return self.__parent.order()
    def base_ring(self): return self.__parent.base_ring()
############################################################################    
    def __repr__(self):
        return "Noncommutative ideal %s of %s" % (str(tuple(self.__gens)),str(self.__parent))
############################################################################
    def groebner_basis(self):
        if not self.__GB:
            self.__GB = interreduce(self.__internal_gens,one_sided='right')
        return self.__GB
############################################################################
    def __add__(self,other):
        if self.__parent != other.__parent:
            raise ValueError("Ideals have to be defined over the same ring.")
        
        return NCIdeal_right(self.__gens + other.__gens, order=self.order())
############################################################################
