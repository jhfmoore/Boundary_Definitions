import numpy as np
from psipy.tracing import FortranTracer
from scipy.interpolate import RegularGridInterpolator as intpr
from scipy.integrate import solve_ivp
from import_data_from_3D_ncfiles import load_data_3D


tsteps = np.arange(10, 1070, 20)

step_size = 0.1
fineness = 1000

planet = "Venus"

if planet == "Venus":
    r_p = 6052

format_tstep_ = lambda tstep: f"t{tstep:05d}"

boundary_points = []

def polar_cap(Bx, By, Bz, r_p, step_size, grid_points, fineness):
    # Analytical expression for polar cap angle (Egan et. al. 2019)
    #cap_angle = np.arcsin(sqrt(r_p/r_s))

    xmin, xmax = x.min(), x.max()
    ymin, ymax = y.min(), y.max()
    zmin, zmax = z.min(), z.max()

    x_range = np.arange(-r_p, r_p, step_size)
    y_range = np.arange(-r_p, r_p, step_size)
    z_range = np.arange(zmax, zmin, -step_size)

    '''
    box_dims = np.array([len(x), len(y), len(z)])

    centre = np.rint(box_dims/2)

    x_range = np.arange(centre[0] - r_p / step_size - 1, centre[0] + r_p / step_size + 1, fineness)
    y_range = np.arange(centre[1] - r_p / step_size - 1, centre[1] + r_p / step_size + 1, fineness)
    z_range = np.arange(centre[2], centre[2] + r_p / step_size + 1, fineness)
    '''
    ranges = [x_range, y_range, z_range]

    boundary_points = []

    Bx = intpr(grid_points, Bx, method='cubic')
    By = intpr(grid_points, By, method='cubic')
    Bz = intpr(grid_points, Bz, method='cubic')

    B_pack = np.array([Bx, By, Bz])

    for k in z_range:
        closed = False
        for j in y_range:
            for i in x_range:
                edge = False
                #r = np.array([i,j,k])
                r = np.array([i, j, k], dtype=float)

                while B_field_calc(B_pack, r).any() and not edge:

                    B_field = B_field_calc(B_pack, r)
                    norm = np.linalg.norm(B_field)

                    #for n in range(3):
                        #if abs(r[n])*2 >= box_dims[n]:
                     #   if r[n] < ranges[n][0] or r[n] > ranges[n][-1]:
                    if not (xmin <= r[0] <= xmax and
                            ymin <= r[1] <= ymax and
                            zmin <= r[2] <= zmax):
                            edge = True
                            break

                    if norm == 0 or np.sqrt(r**2) <= r_p:
                        closed = True
                        boundary_points.append((i,j,k))
                        break

                    r += step_size * B_field / norm

    return np.array(boundary_points)


    
def B_field_calc(B_pack, r):
    x = r[0]
    y = r[1]
    z = r[2]
    B = np.array([B_pack[0](r),
                 B_pack[1](r),
                 B_pack[2](r)])

    norm = np.linalg.norm(B)

    if norm == 0:
        return np.zeros(3)

    return B / norm




def cusps(fineness):
    for long in np.arange(-np.pi/4, np.pi/4, fineness):
        print(0)        
        


def flanks():
    return 0

def dayside():
    return 0

def nightside():
    return 0



for tstep in tsteps:
    tstep_ = format_tstep_(tstep)
    x, y, z, nx0, ny0, nz0, N, T, Vx, Vy, Vz, V, Ex, Ey, Ez, E, Bx, By, Bz, B = load_data_3D('../scratch/26_01_26_venus_0nT/ncfiles/', tstep)
    grid_points = (x, y, z)
    boundary_points.append(polar_cap(Bx, By, Bz, r_p, step_size, grid_points, fineness))
    print(boundary_points)

boundary_points=np.average(np.array(boundary_points))
print()
print(boundary_points)

