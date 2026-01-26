import numpy as np
from psipy.tracing import FortranTracer
from scipy.interpolate import RegularGridInterpolator as intpr
from scipy.integrate import solve_ivp
from import_data_from_3D_ncfiles import load_data_3D


x, y, z, nx0, ny0, nz0, N, T, Vx, Vy, Vz, V, Ex, Ey, Ez, E, Bx, By, Bz, B = load_data_3D('data/24_10_06_magnetic_flip_andrey_venus_trans=40/ncfiles')

def polar_cap(Bx, By, Bz, r_p, r_s, centre, step_size, grid_points, fineness, box_dims):
    cap_angle = np.arcsin(sqrt(r_p/r_s))

    x_range = np.arange(centre[0] - r_p / step_size - 1, centre[0] + r_p / step_size + 1, fineness)
    y_range = np.arange(centre[1] - r_p / step_size - 1, centre[1] + r_p / step_size + 1, fineness)
    z_range = np.arange(centre[2] + r_p / step_size + 1, centre[2], -fineness)

    boundary_points = []
'''
    Bx = B[:, :, :, 0]
    By = B[:, :, :, 1]
    Bz = B[:, :, :, 2]

    Bx = intpr(grid_points, Bx, method='cubic')
    By = intpr(grid_points, By, method='cubic')
    Bz = intpr(grid_points, Bz, method='cubic')
'''
    B_pack = (Bx, By, Bz)

    for k in z_range:
        closed = False
        for j in y_range:
            for i in x_range:
                edge = False
                r = np.array([i,j,k])
                
                while not B_field_calc(B_pack, r).any() and not edge:
                    B_field = B_field_calc(B_pack, r)
                    norm = np.linalg.norm(B_field)

                    if norm == 0 or np.sqrt(r**2) <= r_p:
                        closed = True
                        boundary_points.append((i,j,k))
                        break

                    r += 0.01 * field / norm

                    for n in range(3):
                        if abs(r[n])*2 >= box_dims[n]:
                            edge = True
                
    return np.array(boundary_points)


    
def B_field_calc(B_pack, r):
    B = np.array([B_pack[0][x, y, z],
                 [B_pack[1][x, y, z],
                 [B_pack[2][x, y, z])

    norm = np.linalg.norm(B)

    if norm == 0:
        return np.zeros(3)

    return B / norm

def cusps(fineness):
    for long in np.arange(-np.pi/4, np.pi/4, fineness):
        
        


def flanks():


def dayside():

def nightside():





