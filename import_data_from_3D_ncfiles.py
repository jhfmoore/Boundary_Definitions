
import netCDF4 as nc #used to read nc files
import numpy as np
from numpy import min, max
import os, re, glob, sys #re = regular expression, searching for files, glob = similar search for files, sys = similar to OS
from matplotlib import pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from matplotlib.patches import Circle, Wedge #this is so it adds a visual representation of the planet

# (R, G, B)
colors = [
    (0.5, 0.0, 0.5),  # Purple
    (0.0, 0.0, 1.0),  # Blue
    (0.0, 0.5, 0.5),  # Cyan
    (1.0, 1.0, 0.0),  # Yellow
    (1.0, 0.0, 0.0)   # Red
]
# just defines a colour scheme

# Create colormap
custom_rainbow = LinearSegmentedColormap.from_list('custom_rainbow', colors)

format_tstep = lambda tstep: f'{int(tstep):05d}'
# formats time steps into a 5 number, eg. 00000

####################    
### 3D functions ###
####################  


#not used at all, import 2D is better optimised, 3D is not. 
def import_3D(directory, tstep, verbose=False):
    tstep = format_tstep(tstep)
    dictionnary_data = {}
    #Loop over the ncfiles to find 'Magw' and define useful params from it
    for nc_file in os.listdir(directory):
        if (not(tstep in nc_file) or not('Magw' in nc_file)):
    	    continue    

        f = nc.Dataset(os.path.join(directory, nc_file), 'r')
        print(f'Extracting simulation data for time {tstep}')
        if verbose:
            print(nc_file)
            print('Extracting general sinulation info from Magw...')
        
        coord_sys = f.variables['Coordinate_system'][:].data
        coord_name = b''
        for i in range(0, len(coord_sys)):
            coord_name = coord_name + coord_sys[i]

        coord_name = str(coord_name)[2:].split(' ')[0]

        if coord_name=='simu':
            sgn = -1
        else:
            sgn = +1

        dictionnary_data.update({'r_planet': np.float32(f.variables['r_planet'][:])})
        #print("r_planet =", dictionnary_data['r_planet'])
        dictionnary_data.update({'c_omegapi': f.variables['phys_length'][:]})
        cwp = dictionnary_data['c_omegapi']
        dictionnary_data.update({'x': np.flip(f.variables['X_axis'][:])/cwp})
        dictionnary_data.update({'y': np.flip(f.variables['Y_axis'][:])/cwp})
        dictionnary_data.update({'z': f.variables['Z_axis'][:]/cwp})
        dictionnary_data.update({'gstep' : f.variables['gstep'][:]})

        global x,y,z
        x = dictionnary_data['x']
        y = dictionnary_data['y']
        z = dictionnary_data['z']
        nx,  ny,  nz  = len(x), len(y), len(z)
        nx0, ny0, nz0 = ( int(np.where(abs(x)==min(abs(x)))[0]),
                          int(np.where(abs(y)==min(abs(y)))[0]),
                          int(np.where(abs(z)==min(abs(z)))[0])  ) 

        #dictionnary_data.update({'x': x})
        #dictionnary_data.update({'y': y})
        #dictionnary_data.update({'z': z})
        dictionnary_data.update({'nx0': nx0})
        dictionnary_data.update({'ny0': ny0})
        dictionnary_data.update({'nz0': nz0})

        def extract_3D(A):
            '''
            This function extract the 3D data from the ncfile.
            Do not use this for large runs, where fooling around with the
            3D array is too much for most computers, and just takes ages for no valid reasons

            We use the array.transpose method for the following reason:
            arr = arr[z_axis,y_axis,x_axis]
            new_arr = arr.transpose(2, 1, 0)
            new_arr = new_arr[x_axis,y_axis,z_axis]
            '''  
            A = A.transpose(2, 1, 0)
            A = np.flip(A, axis=0)
            A = np.flip(A, axis=1)

            return A

    #Loop on the ncfiles a second time to extract 2D data (xy and xz planes)
    for nc_file in os.listdir(directory):
        if not(tstep in nc_file and nc_file.endswith('.nc')):
            continue    

        f = nc.Dataset(os.path.join(directory, nc_file), 'r')
        #print(nc_file, f.variables.keys())

        if 'Magw' in nc_file:
            if verbose:
                print('Reading Bx...')
            dictionnary_data.update({'Bx' : sgn*extract_3D(np.array(f.variables['Bx']))})
            if verbose:
                print('Reading By...')
            dictionnary_data.update({'By' : sgn*extract_3D(np.array(f.variables['By']))})
            if verbose:
                print('Reading Bz...')
            dictionnary_data.update({'Bz' : extract_3D(np.array(f.variables['Bz']))})

        elif 'Hsw' in nc_file:
            if verbose:
                print('Reading density...')
            dictionnary_data.update({'N' : extract_3D(np.array(f.variables['Density']))})
            if verbose:
                print('Reading Ux...')
            dictionnary_data.update({'Vx' : sgn*extract_3D(np.array(f.variables['Ux']))})
            if verbose:
                print('Reading Uy...')
            dictionnary_data.update({'Vy' : sgn*extract_3D(np.array(f.variables['Uy']))})               
            if verbose:
                print('Reading Uz...')
            dictionnary_data.update({'Vz' : extract_3D(np.array(f.variables['Uz']))})
            if verbose:
                print('Reading T...')
            dictionnary_data.update({'T' : extract_3D(np.array(f.variables['Temperature']))})

        elif 'Elew' in nc_file:
            if verbose:
                print('Reading Ex...')
            dictionnary_data.update({'Ex' : sgn*extract_3D(np.array(f.variables['Ex']))})
            if verbose:
                print('Reading Ey...')
            dictionnary_data.update({'Ey' : sgn*extract_3D(np.array(f.variables['Ey']))})
            if verbose:
                print('Reading Ez...')
            dictionnary_data.update({'Ez' : extract_3D(np.array(f.variables['Ez']))})

        f.close()
        
    return dictionnary_data

def load_data_3D(data_directory, t, verbose=False):
    simu_data = import_3D(data_directory, t, verbose)
    x, y, z = simu_data['x'], simu_data['y'], simu_data['z']
      
    N = simu_data['N']
    T = simu_data['T']
    Vx = simu_data['Vx']
    Vy = simu_data['Vy']
    Vz = simu_data['Vz']
    Ex = simu_data['Ex']
    Ey = simu_data['Ey']
    Ez = simu_data['Ez']
    Bx = simu_data['Bx']
    By = simu_data['By']
    Bz = simu_data['Bz']
    B = np.sqrt(simu_data['Bx']**2 + simu_data['By']**2 + simu_data['Bz']**2)
    E = np.sqrt(simu_data['Ex']**2 + simu_data['Ey']**2 + simu_data['Ez']**2)
    V = Vx**2+Vy**2+Vz**2
    nx0,  ny0,  nz0 = simu_data['nx0'], simu_data['ny0'], simu_data['nz0']
    
    return x, y, z, nx0, ny0, nz0, N, T, Vx, Vy, Vz, V, Ex, Ey, Ez, E, Bx, By, Bz, B


####################    
### 2D functions ###
####################  

def import_2D(directory, tstep, verbose=False):
    tstep = format_tstep(tstep)
    dictionnary_data = {}
    #Loop over the ncfiles to find 'Magw' and define useful params from it
    for nc_file in os.listdir(directory):
        if (not(tstep in nc_file) or not('Magw' in nc_file)):
    	    continue    

        f = nc.Dataset(os.path.join(directory, nc_file), 'r')
        print(f'Extracting simulation data for time {tstep}')
        if verbose:
            print(nc_file)
            print('Extracting general sinulation info from Magw...')
        
        coord_sys = f.variables['Coordinate_system'][:].data
        coord_name = b''
        for i in range(0, len(coord_sys)):
            coord_name = coord_name + coord_sys[i]

        coord_name = str(coord_name)[2:].split(' ')[0]

        if coord_name=='simu':
            sgn = -1
        else:
            sgn = +1
#this sign flip is determining which direction to flip or not flip the axis
    

        dictionnary_data.update({'r_planet': np.float32(f.variables['r_planet'][:])})
        #print("r_planet =", dictionnary_data['r_planet']) #imports radius of planet, can use later
        dictionnary_data.update({'c_omegapi': f.variables['phys_length'][:]})
        cwp = dictionnary_data['c_omegapi']
        dictionnary_data.update({'x': np.flip(f.variables['X_axis'][:])/cwp})
        dictionnary_data.update({'y': np.flip(f.variables['Y_axis'][:])/cwp})
        dictionnary_data.update({'z': f.variables['Z_axis'][:]/cwp})
        dictionnary_data.update({'gstep' : f.variables['gstep'][:]})

# just getting the x, y and z value from the code, used as global variables

        global x,y,z
        x = dictionnary_data['x']
        y = dictionnary_data['y']
        z = dictionnary_data['z']

        x -= x[len(x)//2]
        y -= y[len(y)//2]
        z -= z[(len(z)-1)//2]
        
        nx,  ny,  nz  = len(x), len(y), len(z)
        nx0, ny0, nz0 = ( int(np.where(abs(x)==min(abs(x)))[0]),
                          int(np.where(abs(y)==min(abs(y)))[0]),
                          int(np.where(abs(z)==min(abs(z)))[0])  )

        #Focus on a region of interest:
        slice_x = slice(-2*nx0-1,None)   #this is for the un_flipped x
        slice_xy = (slice(nz0-1,nz0+1),slice(None),slice_x) # finds a slice in the xy plane
        slice_xz = (slice(None),slice(ny0-1,ny0+1),slice_x)
        
        x = x[:2*nx0]
        dictionnary_data.update({'x': x})
        dictionnary_data.update({'y': y})
        dictionnary_data.update({'z': z})
        dictionnary_data.update({'nx0': nx0})
        dictionnary_data.update({'ny0': ny0})
        dictionnary_data.update({'nz0': nz0})

        def extract_2D(A):
            '''
            This function extract the xy and xy plane data from the ncfile, without ever storing
            the whole 3D array. This is very important for big runs, where fooling around with the
            3D array is too much for most computers, and just takes ages for no valid reasons

            We use the array.transpose method for the following reason:
            arr = arr[z_axis,y_axis,x_axis]
            new_arr = arr.transpose(2, 1, 0)
            new_arr = new_arr[x_axis,y_axis,z_axis]
            X and Y initially point in the wrong direction
            '''  
            A_xy = np.average(A[slice_xy].transpose(2, 1, 0), 2)
            A_xy = np.flip(A_xy, axis=0)
            A_xy = np.flip(A_xy, axis=1)
            # need to do all the transpose and flipping because it is defined in the wrong direction

            A_xz = np.average(A[slice_xz].transpose(2, 1, 0), 1)
            A_xz = np.flip(A_xz, axis=0)

            #A_yz = np.average(A[slice_yz].transpose(2, 1, 0), 0)
            #A_yz = np.flip(A_yz, axis=0)

            del(A) # deletes original array from memory to reduce storage, now only stores relevant data
            return A_xy, A_xz#, A_yz
            # never use yz because it is not coded to cope with that, only expects x planes, eg. xy xz

    #Loop on the ncfiles a second time to extract 2D data (xy and xz planes)
    for nc_file in os.listdir(directory):
        if not(tstep in nc_file) or not(".nc" in nc_file):
            continue    
        #print(directory)
        #print(nc_file)
        f = nc.Dataset(os.path.join(directory, nc_file), 'r')


        # retrieving data from relevant files
        if 'Magw' in nc_file:
            if verbose:
                print('Reading Bx...')
            dictionnary_data.update({'Bx' : sgn*extract_2D(f.variables['Bx'])})
            if verbose:
                print('Reading By...')
            dictionnary_data.update({'By' : sgn*extract_2D(f.variables['By'])})
            if verbose:
                print('Reading Bz...')
            dictionnary_data.update({'Bz' : extract_2D(f.variables['Bz'])})

        elif 'Hsw' in nc_file:
            if verbose:
                print('Reading density...')
            dictionnary_data.update({'N' : extract_2D(f.variables['Density'])})
            if verbose:
                print('Reading Ux...')
            dictionnary_data.update({'Vx' : sgn*extract_2D(f.variables['Ux'])})
            if verbose:
                print('Reading Uy...')
            dictionnary_data.update({'Vy' : sgn*extract_2D(f.variables['Uy'])})               
            if verbose:
                print('Reading Uz...')
            dictionnary_data.update({'Vz' : extract_2D(f.variables['Uz'])})
            if verbose:
                print('Reading T...')
            dictionnary_data.update({'T' : extract_2D(f.variables['Temperature'])})

        elif 'Elew' in nc_file:
            if verbose:
                print('Reading Ex...')
            dictionnary_data.update({'Ex' : sgn*extract_2D(f.variables['Ex'])})
            if verbose:
                print('Reading Ey...')
            dictionnary_data.update({'Ey' : sgn*extract_2D(f.variables['Ey'])})
            if verbose:
                print('Reading Ez...')
            dictionnary_data.update({'Ez' : extract_2D(f.variables['Ez'])})

        elif 'Opl' in nc_file:
            if verbose:
                print('Reading O+ density...')
            dictionnary_data.update({'ON' : extract_2D(f.variables['Density'])})
            if verbose:
                print('Reading r_planet')
            dictionnary_data.update({'r_planet' : f.variables['r_planet'][0]})

        f.close()
        
    return dictionnary_data

# uses import 2D (because optimised) 

def load_data(data_directory, plane, t, verbose=False): # equals here sets this as False by default, can then change this to true later if necessary. 
    simu_data = import_2D(data_directory, t, verbose)
    x, y, z = simu_data['x'], simu_data['y'], simu_data['z']
    
    if plane == 'xy':
        j = 0
        k = y
    if plane == 'xz':
        j = 1
        k = z
    
    Nxk = simu_data['N'][j]
    if "ON" in simu_data.keys():
        ONxk = simu_data['ON'][j]
        r_planet = simu_data['r_planet']
    else:
        ONxk = 0
        r_planet = 0
    Vx_xk = simu_data['Vx'][j]
    Vy_xk = simu_data['Vy'][j]
    Vz_xk = simu_data['Vz'][j]
    Vxk   = np.sqrt(simu_data['Vx'][j]**2 + simu_data['Vy'][j]**2 + simu_data['Vz'][j]**2)
    Bxk   = np.sqrt(simu_data['Bx'][j]**2 + simu_data['By'][j]**2 + simu_data['Bz'][j]**2)
    Exk   = np.sqrt(simu_data['Ex'][j]**2 + simu_data['Ey'][j]**2 + simu_data['Ez'][j]**2)
    Txk   = simu_data['T'][j]
    # all you really want to plot for velocity is vxk (with k representing either y or z)
   
    return x, k, Nxk, ONxk, Vx_xk, Vy_xk, Vz_xk, Vxk, Bxk, Exk, r_planet, Txk

# plot_colourmap is not used currently

def plot_colormap(data_2D, plane):
    '''
    A small function to visualise things quickly
    '''
    if plane=='xy':
        p, k = 0, y
    if plane=='xz':
        p, k = 1, z

    A = data_2D

    plt.pcolor(x, k, A.T);ax=plt.gca(); ax.set_aspect('equal'); ax.invert_xaxis(); plt.show()
    


def colormap(output_directory, x, k, Nxk, plane, tstep, k_shock_list=None,
             x_shock_list=None, k_cut=None, xlims=None, klims=None, density_type="plasma",
             field=None, planet=None, clim=None, is_log_cbar=False):
    
    # density type, if it is plasma then it will plot Hydrogen ions, if it is O+ then it plots oxygen
    # If you are plotting eg. oxygen density will want to define planet, eg. planet=venus
    # field controls type of field, eg. magnetic field, velocity field
    # clim is the colour bar limit, default field is the density
    # is_log_cbar just says whether you want to put the colour bar in log scale
    
    #Nxk.filled(np.nan)
    #Increases the resolution from the default
    plt.rcParams['figure.dpi'] = 300
    plt.rcParams["figure.figsize"] = (8,8)
    #print(f"{np.nanmean(Nxk) = }")
    if is_log_cbar:
        plt.pcolor(x, k, Nxk.T, norm=LogNorm(), cmap=custom_rainbow)
    else:
        plt.pcolor(x, k, Nxk.T, cmap=custom_rainbow)
    if clim:
        plt.clim(*clim)
    if planet:
        #plt.pcolor(x, k, Nxk.T, norm=LogNorm(), cmap=custom_rainbow)
        #plt.clim(5e-8, 5e3)
        plt.ylabel(plane[1] + r' ($R_{'+planet+r'}$)', fontsize=18)
        plt.xlabel(r'x ($R_{'+planet+r'}$)', fontsize=18)
        plt.ylim(-3, 3)
    else:
        #plt.pcolor(x, k, Nxk.T, cmap=custom_rainbow)
        #plt.clim(0,40)
        #plt.clim(0,4)
        plt.ylabel(f'{plane[1]} (di)', fontsize=18)
        plt.xlabel('x (di)', fontsize=18)
    
    if xlims==None:
        plt.xlim((max(x), min(x)))
    else:
        plt.xlim(xlims)
    if klims==None and not(k_shock_list==None):
        plt.ylim((min(k_shock_list), max(k_shock_list)))
    else:
        plt.ylim(klims)
    ax=plt.gca()
    ax.set_aspect('equal')

    # TIME STEP #
    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    props = dict(boxstyle='round', facecolor='wheat', alpha=1)
    plt.text(xmin+(xmax-xmin)*0.05, ymax-(ymax-ymin)*0.05, f'time {tstep}', fontsize=12, bbox=props)
    # this is the bit that plots the time of the run in the top left corner

    # SHOCK #
    if not(x_shock_list==None) and not(k_shock_list==None):
        ax.scatter(x_shock_list, k_shock_list, color='red',s=2.5)

    # hline #
    if k_cut:
        ax.hlines(k_cut, xmin, xmax, color='red', linewidth=2.5)
        
    # COLORBAR #
    # create an axes on the right side of ax. The width of cax will be 5%
    # of ax and the padding between cax and ax will be fixed at 0.05 inch.
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="5%", pad=0.05)
    cbar = plt.colorbar(cax=cax)

    if density_type == "O+":
        radius = 1 
        center = (0, 0)  

        left_half = Wedge(
            center=center,
            r=radius,
            theta1=90,  
            theta2=270, 
            facecolor='darkred', 
            edgecolor='black',
            linewidth=1
        )
        ax.add_patch(left_half)

        right_half = Wedge(
            center=center,
            r=radius,
            theta1=-90,  
            theta2=90,   
            facecolor='lightcoral', 
            edgecolor='black',
            linewidth=1
        )
        ax.add_patch(right_half)
        cbar.set_label(label=r'O$^{+}$(cm$^{-3}$)', rotation=270, fontsize = 16, weight="bold", labelpad=20)
        plt.savefig(os.path.join(output_directory, f'{tstep}_{plane}_O+.png'), bbox_inches='tight', pad_inches=0.05)
    else:
        if field:
            if field[0] == "B":
                label = r'B(nT)'
            elif field[0] == "E":
                label = r'E(eV)'
            elif field[0] == "V":
                if field == "Vxk":
                    label = r'V(ms$^{-1}$)'
                else:
                    label = field[:-1]+plane[-1]+r'(ms$^{-1}$)'
            elif field[0] == "T":
                label = r'T(K)'
        else:
            label = r'N(cm$^{-3}$)'
            field = "N"
        cbar.set_label(label=label, rotation=270, fontsize = 16, weight="bold", labelpad=20)
        if field:
            plt.savefig(os.path.join(output_directory, f'shock_{field[:-1]}{plane[-1]}_{tstep}.png'), bbox_inches='tight', pad_inches=0.05)
    #plt.show()
    plt.clf()
    
####################    
### 1D functions ###
####################
def import_1D(directory, tstep, y_cut=0, z_cut=0, verbose=False):
    tstep = format_tstep(tstep)
    dictionnary_data = {}
    #Loop over the ncfiles to find 'Magw' and define useful params from it
    for nc_file in os.listdir(directory):
        if (not(tstep in nc_file) or not('Magw' in nc_file)):
            continue
        f = nc.Dataset(os.path.join(directory, nc_file), 'r')
        print(f'Extracting simulation data for time {tstep}')
        if verbose:
            print(nc_file)
            print('Extracting general sinulation info from Magw...')
        
        coord_sys = f.variables['Coordinate_system'][:].data
        coord_name = b''
        for i in range(0, len(coord_sys)):
            coord_name = coord_name + coord_sys[i]

        coord_name = str(coord_name)[2:].split(' ')[0]

        if coord_name=='simu':
            sgn = -1
        else:
            sgn = +1

        dictionnary_data.update({'r_planet': np.float32(f.variables['r_planet'][:])})
        dictionnary_data.update({'c_omegapi': f.variables['phys_length'][:]})
        cwp = dictionnary_data['c_omegapi']
        dictionnary_data.update({'x': np.flip(f.variables['X_axis'][:])/cwp})
        dictionnary_data.update({'y': np.flip(f.variables['Y_axis'][:])/cwp})
        dictionnary_data.update({'z': f.variables['Z_axis'][:]/cwp})
        dictionnary_data.update({'gstep' : f.variables['gstep'][:]})

        global x,y,z
        x = dictionnary_data['x']
        y = dictionnary_data['y']
        z = dictionnary_data['z']
        nx,  ny,  nz  = len(x), len(y), len(z)
        nx0, ny0, nz0 = ( int(np.where(abs(x)==min(abs(x)))[0]),
                          int(np.where(abs(y-y_cut)==min(abs(y-y_cut)))[0]),
                          int(np.where(abs(z-z_cut)==min(abs(z-z_cut)))[0])  ) 

        dictionnary_data.update({'x': x})
        dictionnary_data.update({'y': y})
        dictionnary_data.update({'z': z})
        dictionnary_data.update({'nx0': nx0})
        dictionnary_data.update({'ny0': ny0})
        dictionnary_data.update({'nz0': nz0})

        def extract_1D(A):
            '''
            This function extract the line data at y=z=0 from the ncfile, without ever storing
            the whole 3D array. This is very important for big runs, where fooling around with the
            3D array is too much for most computers, and just takes ages for no valid reasons.

            We use the array.transpose method for the following reason:
            arr = arr[z_axis,y_axis,x_axis]
            new_arr = arr.transpose(2, 1, 0)
            new_arr = new_arr[x_axis,y_axis,z_axis]
            '''  
            A_line = A[nz0, ny0, :]
            A_line = np.flip(A_line, axis=0)

            del(A)
            return A_line

    #Loop on the ncfiles a second time to extract 1D data 
    for nc_file in os.listdir(directory):
        if not(tstep in nc_file and nc_file.endswith('.nc')):
            continue    

        f = nc.Dataset(os.path.join(directory, nc_file), 'r')

        if 'Magw' in nc_file:
            if verbose:
                print('Reading Bx...')
            dictionnary_data.update({'Bx' : sgn*extract_1D(f.variables['Bx'])})
            if verbose:
                print('Reading By...')
            dictionnary_data.update({'By' : sgn*extract_1D(f.variables['By'])})
            if verbose:
                print('Reading Bz...')
            dictionnary_data.update({'Bz' : extract_1D(f.variables['Bz'])})

        elif 'Hsw' in nc_file:
            if verbose:
                print('Reading density...')
            dictionnary_data.update({'N' : extract_1D(f.variables['Density'])})
            if verbose:
                print('Reading Ux...')
            dictionnary_data.update({'Vx' : sgn*extract_1D(f.variables['Ux'])})
            if verbose:
                print('Reading Uy...')
            dictionnary_data.update({'Vy' : sgn*extract_1D(f.variables['Uy'])})               
            if verbose:
                print('Reading Uz...')
            dictionnary_data.update({'Vz' : extract_1D(f.variables['Uz'])})
            if verbose:
                print('Reading T...')
            dictionnary_data.update({'T' : extract_1D(f.variables['Temperature'])})

        elif 'Elew' in nc_file:
            if verbose:
                print('Reading Ex...')
            dictionnary_data.update({'Ex' : sgn*extract_1D(f.variables['Ex'])})
            if verbose:
                print('Reading Ey...')
            dictionnary_data.update({'Ey' : sgn*extract_1D(f.variables['Ey'])})
            if verbose:
                print('Reading Ez...')
            dictionnary_data.update({'Ez' : extract_1D(f.variables['Ez'])})

        f.close()
        
    return dictionnary_data

def load_data_1D(data_directory, t, y_cut=0, z_cut=0, verbose=False):
    simu_data = import_1D(data_directory, t, y_cut=y_cut, z_cut=z_cut, verbose=verbose)
    x, y, z = simu_data['x'], simu_data['y'], simu_data['z']
    
    N = simu_data['N']
    Vx = simu_data['Vx']
    Vy = simu_data['Vy']
    Vz = simu_data['Vz']
    B = np.sqrt(simu_data['Bx']**2 + simu_data['By']**2 + simu_data['Bz']**2)
    E = np.sqrt(simu_data['Ex']**2 + simu_data['Ey']**2 + simu_data['Ez']**2)
    
    return x, N, Vx, Vy, Vz, B, E

#Saves 2 given values against eachother for the given times as separate pngs
def scatter_plot_1D(data_directory, output_dir, times, x_axis_name, y_axis_name, x_range = None, y_range = None):
    for t in times:
        x, N, Vx, Vy, Vz, B, E = load_data_1D(data_directory, t)
        x_axis = eval(x_axis_name)
        y_axis = eval(y_axis_name)
        print(f"{x_axis_name}_min = {np.nanmin(x_axis)}\n{x_axis_name}_max = {np.nanmax(x_axis)}")
        print(f"{y_axis_name}_min = {np.nanmin(y_axis)}\n{y_axis_name}_max = {np.nanmax(y_axis)}")
        plt.scatter(x_axis, y_axis)
        if x_range:
            plt.xlim(*x_range)
        if y_range:
            plt.ylim(*y_range)
        plt.xlabel(f"{x_axis_name}(t={t})")
        plt.ylabel(f"{y_axis_name}(t={t})")
        plt.grid()
        plt.plot()
        plt.savefig(os.path.join(output_directory, f"{x_axis_name}_vs_{y_axis_name}_{format_tstep(t)}"))
        plt.close()

# plots the 2d graphs, if you want to do this regularly should probably edit this

def plot_2D(data_directory, output_directory, times, plane,
            density_type="plasma", field=None, planet=None, 
            clim=None, is_log_cbar=False):
    for t in times:
        x, k, Nxk, ONxk, Vx_xk, Vy_xk, Vz_xk, Vxk, Bxk, Exk, r_planet, Txk = load_data(data_directory, plane, t)
        if density_type == "plasma":
            if field:
                colormap(output_directory, x, k, eval(field), plane, format_tstep(t), # eval draws on the data for the type of field specified, eg. the Bxk
                    field=field, clim=clim, is_log_cbar=is_log_cbar)
            else:
                colormap(output_directory, x, k, Nxk, plane, format_tstep(t),
                    clim=clim, is_log_cbar=is_log_cbar)
        elif density_type == "O+":
            # Normalising
            x /= r_planet
            k /= r_planet
            colormap(output_directory, x, k, ONxk, plane, format_tstep(t), 
                density_type="O+", planet=planet, clim=clim, is_log_cbar=is_log_cbar)

# 

def get_fields(directory, tstep, field="B", verbose=False):
    def extract_2D(A):
            '''
            This function extract the xy and xy plane data from the ncfile, without ever storing
            the whole 3D array. This is very important for big runs, where fooling around with the
            3D array is too much for most computers, and just takes ages for no valid reasons

            We use the array.transpose method for the following reason:
            arr = arr[z_axis,y_axis,x_axis]
            new_arr = arr.transpose(2, 1, 0)
            new_arr = new_arr[x_axis,y_axis,z_axis]
            X and Y initially point in the wrong direction
            '''
            A_xy = np.average(A[slice_xy].transpose(2, 1, 0), 2)
            A_xy = np.flip(A_xy, axis=0)
            A_xy = np.flip(A_xy, axis=1)

            A_xz = np.average(A[slice_xz].transpose(2, 1, 0), 1)
            A_xz = np.flip(A_xz, axis=0)

            #A_yz = np.average(A[slice_yz].transpose(2, 1, 0), 0)
            #A_yz = np.flip(A_yz, axis=0)

            del(A)
            return A_xy, A_xz#, A_yz

    for nc_file in os.listdir(directory):
        if (not(tstep in nc_file) or not('Magw' in nc_file)):
            continue

        f = nc.Dataset(os.path.join(directory, nc_file), 'r')
        print(f'Extracting simulation data for time {tstep}')
        if verbose:
            print(nc_file)
            print('Extracting general sinulation info from Magw...')

        coord_sys = f.variables['Coordinate_system'][:].data
        coord_name = b''
        for i in range(0, len(coord_sys)):
            coord_name = coord_name + coord_sys[i]

        coord_name = str(coord_name)[2:].split(' ')[0]

        if coord_name=='simu':
            sgn = -1
        else:
            sgn = +1

        cwp = f.variables['phys_length'][:]
        x = np.flip(f.variables['X_axis'][:])/cwp
        y = np.flip(f.variables['Y_axis'][:])/cwp
        z = f.variables['Z_axis'][:]/cwp

        x -= x[len(x)//2]
        y -= y[len(y)//2]
        z -= z[(len(z)-1)//2]

        nx,  ny,  nz  = len(x), len(y), len(z)
        nx0, ny0, nz0 = ( int(np.where(abs(x)==min(abs(x)))[0]),
                          int(np.where(abs(y)==min(abs(y)))[0]),
                          int(np.where(abs(z)==min(abs(z)))[0])  )

        #Focus on a region of interest:
        slice_x = slice(-2*nx0-1,None)   #this is for the un_flipped x
        slice_xy = (slice(nz0-1,nz0+1),slice(None),slice_x)
        slice_xz = (slice(None),slice(ny0-1,ny0+1),slice_x)
        break

    if field == "B":
        for nc_file in os.listdir(directory):
            if ('Magw' in nc_file and tstep in nc_file):
                with nc.Dataset(os.path.join(directory, nc_file), 'r') as f:
                    if verbose:
                        print('Reading Bx...')
                    Bx = sgn*extract_2D(f.variables['Bx'])
                    if verbose:
                        print('Reading By...')
                    By = sgn*extract_2D(f.variables['By'])
                    if verbose:
                        print('Reading Bz...')
                    Bz = extract_2D(f.variables['Bz'])
                break
        return Bx, By, Bz
    elif field == "E":
        for nc_file in os.listdir(directory):
            if ('Elew' in nc_file and tstep in nc_file):
                with nc.Dataset(os.path.join(directory, nc_file), 'r') as f:
                    if verbose:
                        print('Reading Ex...')
                    Ex = sgn*extract_2D(f.variables['Ex'])
                    if verbose:
                        print('Reading Ey...')
                    Ey = sgn*extract_2D(f.variables['Ey'])
                    if verbose:
                        print('Reading Ez...')
                    Ez = extract_2D(f.variables['Ez'])
                break
        return Ex, Ey, Ez

def plot_t_vs_field(data_directory, output_directory, times, field = "B", location=(0,0,0)):
    field_x = []
    field_y = []
    field_z = []
    field_mag = []
    if field == "B":
        for t in times:
            #print("Plotting t =", t)
            Bx, By, Bz = get_fields(data_directory, format_tstep(t))
            #print(np.array(Bx).shape)
            field_x.append(Bx:=Bx[location[0]][0][0])
            field_y.append(By:=By[location[1]][0][0])
            field_z.append(Bz:=Bz[location[2]][0][0])
            field_mag.append(np.sqrt(Bx**2 + By**2 + Bz**2))
    elif field == "E":
        for t in times:
            #print("Plotting t =", t)
            Ex, Ey, Ez = get_fields(data_directory, format_tstep(t))
            field_x.append(Ex:=Ex[location[0]][0][0])
            field_y.append(Ey:=Ey[location[1]][0][0])
            field_z.append(Ez:=Ez[location[2]][0][0])
            field_mag.append(np.sqrt(Ex**2 + Ey**2 + Ez**2))
    print("times:")
    print(times)
    print("field_mag")
    #print(field_mag)
    plt.plot(times, field_mag)
    plt.xlabel("time $\Omega_{ci}^{-1}$")
    if field[0] == "B":
        plt.ylabel("B (nT)")
    elif field[0] == "E":
        plt.ylabel("E (eV)")
    plt.savefig(os.path.join(output_directory, f"{field}_vs_time.png"))
    plt.clf()


def load_line_data(data_directory, plane, t, verbose=False):
    simu_data = import_2D(data_directory, t, verbose)
    x, y, z = simu_data['x'], simu_data['y'], simu_data['z']

    if plane == 'xy':
        j = 0
        k = y
        Bx = simu_data['Bx'][j]
        Bk = simu_data['By'][j]
    if plane == 'xz':
        j = 1
        k = z
        Bx = simu_data['Bx'][j]
        Bk = simu_data['Bz'][j]

    return x, k, Bx, Bk


def plot_field_lines(data_directory, output_directory, times, plane, density_type="plasma", field=None, planet=None, clim=None, is_log_cbar=False, location=(0,0,0)):
    for t in times:
        x, k, Nxk, ONxk, Vx_xk, Vy_xk, Vz_xk, Vxk, Bxk, Exk, r_planet, Txk = load_data(data_directory, plane, t)
        #print("Plotting t =", t)
        x, k, Bx, Bk = load_line_data(data_directory, plane, format_tstep(t))

        plt.streamplot(np.around(k, 3), np.around(x, 3), Bx, Bk)

#        x_coords = np.array([min(x) + i * (max(x) - min(y))/1000 for i in range(1000)])
#        k_coords = np.array([min(k) + i * (max(k) - min(y))/1000 for i in range(1000)])
#
#        B_mag = []
#        B_dir = []
#
#        for i in range(len(Bx)):
#            mag_row = []
#            dir_row = []
#            for j in range(len(Bk)):
#                mag_row.append(np.sqrt(Bx[i][j]**2 + Bk[i][j]**2))
#                dir_row.append(np.arctan(Bk[i][j] / Bx[i][j]))
#            B_mag.append(mag_row)
#            B_dir.append(dir_row)
#
#        B_mag = np.array(B_mag)
#        B_dir = np.array(B_dir)#
#        plt.quiver(x_coords, k_coords, B_mag, B_dir)
        plt.savefig(f'{output_directory}/field_lines/{field}_field_lines_t={format_tstep(t)}.png')
        plt.clf()

##def plot_3D(data_directory, output_directory, times, plane):
##    for t in times:
##        x, y, z, nx0, ny0, nz0, N, T, Vx, Vy, Vz, V, Ex, Ey, Ez, E, Bx, By, Bz, B = load_data_3D(data_directory, t)
##        print(N)
##        exit
##        #colormap(output_directory, eval(plane[0]), eval(plane[1]), N, plane, format_tstep(t))
#Only runs this code if this file is being ran directly
#(e.g. not if it's been imported by another python file)

def get_times(directory):
    pattern = re.compile(r"Magw_\d{2}_\d{2}_\d{2}_t(\d+)\.nc")
    times = []

    for filename in os.listdir(directory):
        match = pattern.match(filename)
        if match:
            times.append(int(match.group(1)))

    times.sort()

    return times

if __name__ == "__main__":
    base_directory = os.path.join("25_01_26_venus_test")
    data_directory = os.path.join(base_directory, "ncfiles")
    output_directory = os.path.join(base_directory, "analysis")
    if not os.path.isdir(output_directory):
        os.mkdir(output_directory)
    times = get_times(data_directory)
    #plot_t_vs_field(data_directory, output_directory, times)
    print(times)
    #scatter_plot_1D(data_directory, output_directory, times, "x", "N", y_range=(0, 65))
    #scatter_plot_1D(data_directory, output_directory, times, "x", "Vx", x_range=(-310, 300), y_range=(-1250, 715))
    #scatter_plot_1D(data_directory, output_directory, times, "x", "Vy", x_range=(-310, 300), y_range=(-945, 1110))
    #scatter_plot_1D(data_directory, output_directory, times, "x", "Vz", x_range=(-310, 300), y_range=(-960, 862))
    #scatter_plot_1D(data_directory, output_directory, times, "x", "B", x_range=(-310, 300), y_range=(0, 85))
    #scatter_plot_1D(data_directory, output_directory, times, "x", "E", x_range=(-310, 300), y_range=(0, 4.5e-6))
    #scatter_plot_1D(data_directory, output_directory, times, "x", "E")
    # print("Density")
    #plot_2D(data_directory, output_directory, times, "xz")
    # print("Velocity:")
    plot_2D(data_directory, output_directory, times, "xz", field="Vxk", clim=(-1e4, 1e4))
    # print("Temperature:")
    plot_2D(data_directory, output_directory, times, "xz", field="Txk", clim=(0, 0.5e4))
    #print("Magnetism:")
    #print('Field lines:')
    #plot_field_lines(data_directory, output_directory, times, 'xz', field='B')
    plot_2D(data_directory, output_directory, times, "xz", field="Bxk", clim=(0, 1e2))
    # print("Done")
    plot_2D(data_directory, output_directory, times, "xz", field="Vz_xk", clim=(-1e4, 1e4))
    plot_2D(data_directory, output_directory, times, "xz", field="Vz_xk")
    plot_2D(data_directory, output_directory, times, "xy", field="Vy_xk", clim=(-1e4, 1e4))
    plot_2D(data_directory, output_directory, times, "xz")
    plot_2D(data_directory, output_directory, times, "xz", density_type="O+", planet="Earth", is_log_cbar=True, clim=(5e-8, 5e3))
    # potential test clim: clim=(5e-8, 5e3), can add is_log_cbar=True
    plot_2D(data_directory, output_directory, times, "xy", density_type="O+", planet="Earth")
    

