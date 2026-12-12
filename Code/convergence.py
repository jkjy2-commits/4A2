#
#   plot_conv_compare
#
#   Script to compare convergence histories of two runs executed using the
#   4A2 solver on the same graph.
#
#   Change to the directory you want to execute the script within and execute
#   with "python path_to_script/plot_conv_compare.py casename1 casename2"

# Import modules and functions
from routines import *
from matplotlib.lines import Line2D

def main():

    # Check that two case names were given
    if len(sys.argv) < 3:
        print('Usage: python plot_conv_compare.py casename1 casename2')
        sys.exit(1)

    # Case names are the last two command line arguments
    case1, case2 = sys.argv[-2], sys.argv[-1]

    # Read the convergence histories from file
    l1 = read_conv('conv_' + case1 + '.csv')
    l2 = read_conv('conv_' + case2 + '.csv')
    runs = [(case1, l1), (case2, l2)]

    # Open figure window for all residual data
    plt.figure(figsize=[9.6,7.2]); ax = plt.axes(); cols = gen_cols()
    ax.set_xlabel('Iteration'); ax.set_ylabel('Residual')

    # Set y-axis as a log scale and turn on the gridlines
    ax.set_yscale('log'); ax.tick_params(direction='in',which='both')
    ax.grid(linestyle='-',color=[0.6,0.6,0.6],linewidth=0.5)
    ax.grid(linestyle='-',color=[0.8,0.8,0.8],linewidth=0.5,which='minor',
        axis='y')

    # 2x4 nested list of residuals and names for legend
    fieldnames = [['dro_max', 'droe_max', 'drovx_max', 'drovy_max'],
        ['dro_avg', 'droe_avg', 'drovx_avg', 'drovy_avg']]
    colnames = ['dro', 'droe', 'drovx', 'drovy']

    # Line style for each run (case 1 solid, case 2 dotted-dash), and
    # line width / alpha to separate max (m=0) from average (m=1) residuals
    run_styles = ['-', '-.']
    stat_widths = [1.8, 0.9]

    # Plot the residuals of both runs on the same axes
    for r, (case, l) in enumerate(runs):
        for m in range(len(fieldnames)):
            for n, name in enumerate(fieldnames[m]):
                ax.plot(l['nstep'], l[name], color=cols[n,:],
                    linestyle=run_styles[r], linewidth=stat_widths[m])

    # Build a legend: colours = variables, line style = run, width = max/avg
    handles = []
    for n, cname in enumerate(colnames):
        handles.append(Line2D([0], [0], color=cols[n,:], linewidth=1.5,
            label=cname))
    for r, (case, l) in enumerate(runs):
        handles.append(Line2D([0], [0], color='k', linestyle=run_styles[r],
            linewidth=1.5, label=case))
    handles.append(Line2D([0], [0], color='k', linewidth=stat_widths[0],
        label='max'))
    handles.append(Line2D([0], [0], color='k', linewidth=stat_widths[1],
        label='avg'))
    ax.legend(handles=handles, ncol=2)

    # Show all the plots
    plt.show()


main()