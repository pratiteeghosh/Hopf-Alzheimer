import numpy as np
import scipy.io as sio
import matplotlib.pyplot as plt
import nibabel as nib
from nilearn import datasets, plotting
import os
from glob import glob

os.makedirs('R2/brainimages', exist_ok=True)

# Load AAL atlas
aal_atlas = datasets.fetch_atlas_aal()
img_filepath = aal_atlas.maps
atlas_img = nib.load(img_filepath)
atlas_data = atlas_img.get_fdata()

# AAL labels for 90 regions
labels = [2001, 2002, 2101, 2102, 2111, 2112, 2201, 2202, 2211, 2212, 2301, 2302, 2311, 2312, 2321, 2322, 2331, 2332, 2401, 2402, 2501, 2502, 2601, 2602, 2611, 2612, 2701, 2702, 3001, 3002, 4001, 4002, 4011, 4012, 4021, 4022, 4101, 4102, 4111, 4112, 4201, 4202, 5001, 5002, 5011, 5012, 5021, 5022, 5101, 5102, 5201, 5202, 5301, 5302, 5401, 5402, 6001, 6002, 6101, 6102, 6201, 6202, 6211, 6212, 6221, 6222, 6301, 6302, 6401, 6402, 7001, 7002, 7011, 7012, 7021, 7022, 7101, 7102, 8101, 8102, 8111, 8112, 8121, 8122, 8201, 8202, 8211, 8212, 8301, 8302, 9001, 9002, 9011, 9012, 9021, 9022, 9031, 9032, 9041, 9042, 9051, 9052, 9061, 9062, 9071, 9072, 9081, 9082, 9100, 9110, 9120, 9130, 9140, 9150, 9160, 9170]
atlas_dict = {i: label for i, label in enumerate(labels)}

# Define groups and load data
groups = ['CN', 'EMCI', 'LMCI', 'AD']
group_gec_matrices = {group: [] for group in groups}

# Load all .mat files and group by patient type
mat_files = glob("data/R1/GEC/*.mat")  # Adjust path as needed
print("length of files",len(mat_files))

for file in mat_files:
   filename = os.path.basename(file)  # Get just filename without folder path
   group = filename.split('_')[0]  # Extract group from filename
   if group in groups:
       try:
           matdata = sio.loadmat(file)
           # Extract GEC from your step_02 output structure
           gec_matrix = matdata['results']['LIN_HOPF_INDIV'][0,0]['GEC'][0,0]  # Navigate through MATLAB struct
           # Optional: check if both fitness measures are > 0.4
           fittFC = matdata['results']['LIN_HOPF_INDIV'][0,0]['fittFC'][0,0][0,0]
           fittCVtau = matdata['results']['LIN_HOPF_INDIV'][0,0]['fittCVtau'][0,0][0,0]
           
           # Only include high-quality fits
           if fittFC > 0.4 and fittCVtau > 0.4:
               group_gec_matrices[group].append(gec_matrix)
           else:
               print(f"Skipping {filename}: fittFC={fittFC:.3f}, fittCVtau={fittCVtau:.3f}")
       except Exception as e:
              print(f"Error loading {filename}: {e}")

for group in groups:
    print(f"{group}: {len(group_gec_matrices[group])} patients loaded")

# Calculate mean GEC matrices for each group
mean_gec_matrices = {}
for group in groups:
   if group_gec_matrices[group]:
        mean_gec_matrices[group] = np.mean(group_gec_matrices[group], axis=0)
        print(f"{group}: {len(group_gec_matrices[group])} patients")

#Calculate GEC metrics for each group
metrics = ['GEC_in', 'GEC_out', 'GEC_total']
group_metrics = {group: {} for group in groups}

for group, mean_matrix in mean_gec_matrices.items():
   # Create a copy of the matrix and set diagonal to NaN
    matrix_no_diag = mean_matrix.copy()
    np.fill_diagonal(matrix_no_diag, np.nan)
    
    
    # GEC in: row-wise sum (incoming connections) - ignoring diagonal
    gec_in = np.nansum(mean_matrix, axis=1)
    # GEC out: column-wise sum (outgoing connections) - ignoring diagonal
    gec_out = np.nansum(mean_matrix, axis=0)
    # GEC total: sum of in and out
    gec_total = gec_in + gec_out
    print(f"{group} - GEC_in: {np.max(gec_in):.4f}, GEC_out: {np.max(gec_out):.4f}, GEC_total: {np.max(gec_total):.4f}")
   
    group_metrics[group] = {
        'GEC_in': gec_in,
        'GEC_out': gec_out, 
        'GEC_total': gec_total
    }
# Calculate global min/max across all groups and metrics for consistent colorbar
all_values = []
for group in groups:
    if group in group_metrics:
        for metric in metrics:
            
            all_values.extend(group_metrics[group][metric])

vmin, vmax = np.min(all_values), np.max(all_values)
print(f"Global range: {vmin:.4f} to {vmax:.4f}")

# Function to create brain visualization
def create_combined_brain_plot(group_data,group_name):
    """Create a single figure with 3 subplots (in, out, total) for one group"""
    
    fig = plt.figure(figsize=(20, 6), facecolor='white')  # Set white background
    fig.suptitle(f'Group {group_name} - GEC Metrics (n={len(group_gec_matrices[group_name])} subjects)', 
                 fontsize=20, fontweight='bold', color='black')  # Increased font size and black color
    
    metric_titles = ['GEC In (Incoming)', 'GEC Out (Outgoing)', 'GEC Total']
    metric_keys = ['GEC_in', 'GEC_out', 'GEC_total']
    
    for i, (metric_key, metric_title) in enumerate(zip(metric_keys, metric_titles)):
        # Create brain data for this metric
        brain_data = np.zeros_like(atlas_data)
        gec_values = group_data[metric_key]
        
        # Map GEC values to brain regions
        for j, gec_val in enumerate(gec_values[:90]):
            if not np.isnan(gec_val):
                region_mask = atlas_data == atlas_dict[j]
                if np.sum(region_mask) > 0:
                    brain_data[region_mask] = gec_val
        
        # Create brain image
        gec_brain_img = nib.Nifti1Image(brain_data, atlas_img.affine)
        
        # Create subplot
        ax = plt.subplot(1, 3, i + 1)
        ax.set_facecolor('white')  # Set subplot background to white
        
        # Plot brain
        plotting.plot_glass_brain(
            gec_brain_img, 
            display_mode='ortho',
            colorbar=True,
            cmap='RdYlBu_r', 
            plot_abs=False,
            vmin=vmin, 
            vmax=vmax,
            axes=ax,
            annotate=True,
            black_bg=False  # Remove black background
        )
        
        # Set title color to black with larger font
        ax.set_title(metric_title, fontsize=30, color='black', fontweight='bold', pad=20)

        # Ensure the axes background is white
        ax.patch.set_facecolor('white')
        ax.figure.patch.set_facecolor('white')
    
    plt.tight_layout()
    plt.savefig(f'R2/brainimages/{group_name}_combined.png', dpi=300, bbox_inches='tight', 
                facecolor='white', edgecolor='none')  # Save with white background
    plt.close()
    print(f"Saved combined visualization: {group_name}_combined.png")


# Generate combined brain plots for each group
for group in groups:
    if group in group_metrics:
        create_combined_brain_plot(group_metrics[group], group)
print("All brain visualizations saved to results/brainimages/")