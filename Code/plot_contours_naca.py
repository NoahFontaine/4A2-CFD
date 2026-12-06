#
#   plot_contours
#                               
#   Script to plot a converged flowfield from the 4A2 solver
#
#   Change to the directory you want to execute the script within and execute 
#   with "python path_to_script/plot_contours.py casename"

# Import modules and functions
from routines import *

def main():

    # Construct full filenames to read the run data
    inname = 'input_' + sys.argv[-1] + '.txt'
    outname = 'out_final_' + sys.argv[-1] + '.bin'

    # Read the settings and the case from file
    av = read_settings(inname)
    g = read_case_naca(outname)
    blocks = [
        calc_secondary(av, cut_block(g, n))
        for n in range(g['nn'])
    ]

    # When presenting results all values should be non-dimensionalised. Two
    # variables of interest might be:
    #    1. Static pressure coefficient, (p - p_ref) / (pstag_ref - p_ref)
    #    2. Mach number, v / (ga * rgas * t)**0.5

    # First complete the "calc_secondary" function within "routines.py" to
    # calculate static pressure and Mach number, and any others you want!
    # Use the "cut_i", "mass_av" AND "area_av" functions to calculate the
    # reference pressures at the inlet plane and therefore the static pressure
    # coefficient
    # INSERT
    for b in blocks:
        b['pstag'] = b['p'] * (
            1 + 0.5 * (av['gam'] - 1) * b['mach']**2
        )**(av['gam'] / (av['gam'] - 1))
    c = cut_i(blocks[g['n_in'] - 1],0)
    p_ref,_ = area_av(c,'p')
    pstag_ref,_ = mass_av(c,'pstag')
    p_entropy_ref,_ = mass_av(c,'p')
    t_entropy_ref,_ = mass_av(c,'t')
    for b in blocks:
        b['cp'] = (b['p'] - p_ref) / (pstag_ref - p_ref)
        b['p0_ratio'] = b['pstag'] / pstag_ref
        b['entropy_rise'] = (
            av['gam'] / (av['gam'] - 1)
            * np.log(b['t'] / t_entropy_ref)
            - np.log(b['p'] / p_entropy_ref)
        )
    # END INSERT

    # Specify the parameters to plot
    fieldnames = ['cp', 'mach', 'p0_ratio', 'entropy_rise']
    colnames = [
        'Static pressure coefficient',
        'Mach number',
        'Stagnation pressure ratio, $\\frac{p_0}{p_{0,in}}$',
        'Entropy rise, $\\frac{ds}{R}$',
    ]

    # Plot the calculated non-dimensional parameters to show the flow solution
    for n,name in enumerate(fieldnames):

        # Open figure window
        fig = plt.figure(figsize=[9.6,7.2]); ax = plt.axes();
    
        # Set aspect ratio as equal and remove axes labels
        ax.set_aspect('equal',adjustable='box'); ax.axis('off')
 
        # Use the same color scale for every block
        values = np.concatenate([b[name].ravel() for b in blocks])
        vmin = np.nanmin(values)
        vmax = np.nanmax(values)
        hc = None
        for b in blocks:
            hc = ax.pcolormesh(
                b['x'], b['y'], b[name], shading='gouraud',
                vmin=vmin, vmax=vmax,
            )

        # Add colorbar with variable name
        colorbar(hc,colnames[n])

        # Add Mach = 1 contours
        # if name == 'mach':
        #     mach_levels = np.arange(
        #         np.floor(vmin / 0.05) * 0.05,
        #         vmax + 0.05,
        #         0.05,
        #     )
        #     for b in blocks:
        #         ax.contour(b['x'],b['y'],b['mach'],mach_levels,colors='w',
        #             linewidths=0.5)

        # Draw the walls of each block
        for b in blocks:
            plot_wall(ax,b,False)

        # Zoom in on the airfoil, which has a unit chord.
        ax.set_xlim(-0.4, 1.4)
        ax.set_ylim(-0.4, 0.4)

        # Show all the plots
        plt.savefig(
            f'contour_plots_{sys.argv[-1]}_{name}.png',
            dpi=300,
            bbox_inches='tight',
        )

    
main()
