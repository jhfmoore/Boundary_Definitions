import numpy as np
from psipy.tracing import FortranTracer

def polar_cap(r_p, r_s, fineness=100):
    cap_angle = np.arcsin(sqrt(r_p/r_s))

    for long in np.arange(2*np.pi, fineness):
        lat = np.pi
        closed = False
        while lat > 0 and not closed:
            lat -= np.pi/fineness
            # trace field line here
            # if found to be closed:
            #   closed = True


def cusps(fineness):
    for long in np.arange(-np.pi/4, np.pi/4, fineness):
        


def flanks():


def dayside():

def nightside():





