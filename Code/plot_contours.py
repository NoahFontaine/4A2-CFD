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
    g = read_case(outname)

    # When presenting results all values should be non-dimensionalised. Two
    # variables of interest might be:
    #    1. Static pressure coefficient, (p - p_ref) / (pstag_ref - p_ref)
    #    2. Mach number, v / (ga * rgas * t)**0.5

    # First complete the "calc_secondary" function within "routines.py" to
    # calculate static pressure and Mach number, and any others you want!
    g = calc_secondary(av,g)    

    # Use the "cut_i", "mass_av" AND "area_av" functions to calculate the
    # reference pressures at the inlet plane and therefore the static pressure
    # coefficient
    # INSERT
    c = cut_i(g,0)
    p_ref,_ = area_av(c,'p')
    pstag_ref,_ = mass_av(c,'pstag')
    entropy_ref,_ = mass_av(c,'entropy')
    g['cp'] = (g['p'] - p_ref) / (pstag_ref - p_ref)
    g['pstag'] = g['pstag'] / pstag_ref
    g['entropy'] = g['entropy'] / entropy_ref - 1.0
    # END INSERT

    # Specify the parameters to plot
    fieldnames = ['cp', 'mach', 'pstag', 'entropy']
    colnames = [
        'Static pressure coefficient',
        'Mach number',
        'Stagnation pressure / inlet stagnation pressure',
        'Entropy variation',
    ]

    # Plot the calculated non-dimensional parameters to show the flow solution
    for n,name in enumerate(fieldnames):

        # Open figure window
        fig = plt.figure(figsize=[9.6,7.2]); ax = plt.axes();
    
        # Set aspect ratio as equal and remove axes labels
        ax.set_aspect('equal',adjustable='box'); ax.axis('off')
 
        # Plot filled contour levels
        hc = ax.pcolormesh(g['x'],g['y'],g[name],shading='gouraud')

        # Add colorbar with variable name
        colorbar(hc,colnames[n])

        # Add Mach = 1 contours
        if name == 'mach':
            mach_levels = np.arange(
                np.floor(np.nanmin(g['mach']) / 0.05) * 0.05,
                np.nanmax(g['mach']) + 0.05,
                0.05,
            )
            ax.contour(g['x'],g['y'],g['mach'],mach_levels,colors='w',
                linewidths=0.5)

        # Draw the walls of the block
        plot_wall(ax,g)

        # Show all the plots
        plt.savefig(
            f'contour_plots_{sys.argv[-1]}_{name}.png',
            dpi=300,
            bbox_inches='tight',
        )

    
main()
