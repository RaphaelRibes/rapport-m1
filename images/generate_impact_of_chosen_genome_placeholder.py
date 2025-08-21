import numpy as np
import matplotlib.pyplot as plt

populations = [
    'Narbonne',
    'Moulin\nMatei',
    'Banlyus',
    'Salse',
    'ESP099',
    'Salagou',
    'F20043',
    'Durban'
]

# make a diagonal matrix with 1s on the diagonal and 0s elsewhere
def generate_impact_of_chosen_genome_placeholder():
    # Create a 8x8 matrix with 1s on the diagonal
    matrix = np.eye(8)
    mask = np.triu(np.ones_like(matrix), k=1)
    matrix = np.ma.array(matrix, mask=mask)

    # Create a figure and axis
    fig, ax = plt.subplots(figsize=(8, 8))

    # Display the matrix as an image
    cax = ax.matshow(matrix, cmap='viridis')

    # Add a colorbar
    fig.colorbar(cax, fraction=0.045, pad=0.05)

    # Set the ticks and labels
    ax.set_xticks(np.arange(8))
    ax.set_yticks(np.arange(8))
    ax.set_xticklabels(populations)
    ax.set_yticklabels(populations)
    ax.xaxis.set_ticks_position('bottom')

    # Remove edges
    for edge in ['top', 'right', 'left', 'bottom']:
        ax.spines[edge].set_visible(False)

    # Set the title
    ax.set_title('Impact of Chosen Genome Placeholder', pad=20)
    # Save the figure
    plt.tight_layout()
    plt.savefig('impact_of_chosen_genome_placeholder.png', bbox_inches='tight', dpi=300)

if __name__ == "__main__":
    generate_impact_of_chosen_genome_placeholder()
    print("Impact of chosen genome placeholder image generated successfully.")