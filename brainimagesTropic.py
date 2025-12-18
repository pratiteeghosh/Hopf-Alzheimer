import numpy as np
import scipy.io as sio
import matplotlib.pyplot as plt
import nibabel as nib
from nilearn import datasets, plotting
import os
from glob import glob

os.makedirs('R1/brainimagesTropic', exist_ok=True)

# Load AAL atlas
aal_atlas = datasets.fetch_atlas_aal()
img_filepath = aal_atlas.maps
atlas_img = nib.load(img_filepath)
atlas_data = atlas_img.get_fdata()

# AAL labels for 90 regions
labels = [2001, 2002, 2101, 2102, 2111, 2112, 2201, 2202, 2211, 2212, 2301, 2302, 2311, 2312, 2321, 2322, 2331, 2332, 2401, 2402, 2501, 2502, 2601, 2602, 2611, 2612, 2701, 2702, 3001, 3002, 4001, 4002, 4011, 4012, 4021, 4022, 4101, 4102, 4111, 4112, 4201, 4202, 5001, 5002, 5011, 5012, 5021, 5022, 5101, 5102, 5201, 5202, 5301, 5302, 5401, 5402, 6001, 6002, 6101, 6102, 6201, 6202, 6211, 6212, 6221, 6222, 6301, 6302, 6401, 6402, 7001, 7002, 7011, 7012, 7021, 7022, 7101, 7102, 8101, 8102, 8111, 8112, 8121, 8122, 8201, 8202, 8211, 8212, 8301, 8302, 9001, 9002, 9011, 9012, 9021, 9022, 9031, 9032, 9041, 9042, 9051, 9052, 9061, 9062, 9071, 9072, 9081, 9082, 9100, 9110, 9120, 9130, 9140, 9150, 9160, 9170]
atlas_dict = {i: label for i, label in enumerate(labels)}

# Load hierarchical levels data from MATLAB output
hierarchical_data_path = "data/R1/resultsTrophicCoherence/hierarchical_levels.mat"

try:
    hierarchical_data = sio.loadmat(hierarchical_data_path)
    group_hierarchical_levels = hierarchical_data['group_hierarchical_levels']
    print("Loaded hierarchical levels data successfully")
    
    # Extract group data - MATLAB struct format
    groups = ['CN', 'EMCI', 'LMCI', 'AD']
    group_trophic_levels = {}
    
    for group in groups:
        try:
            # Access MATLAB struct field
            group_data = group_hierarchical_levels[group][0,0][0]  # Navigate MATLAB struct
            group_trophic_levels[group] = group_data
            print(f"{group}: {len(group_data)} regions, range: [{np.min(group_data):.3f}, {np.max(group_data):.3f}]")
        except (KeyError, IndexError) as e:
            print(f"Warning: Could not load data for group {group}: {e}")
            
except FileNotFoundError:
    print(f"Error: Could not find hierarchical levels file at {hierarchical_data_path}")
    print("Please run GECprofilesTropicDeco.m first to generate the hierarchical levels data")
    exit()

# Calculate global min/max across all groups for consistent colorbar
all_values = []
for group in groups:
    if group in group_trophic_levels:
        all_values.extend(group_trophic_levels[group])

vmin, vmax = np.min(all_values), np.max(all_values)
print(f"Global trophic level range: {vmin:.4f} to {vmax:.4f}")

# Function to create brain visualization for all groups together
def create_all_groups_brain_plot():
    """Create a single figure with 4 subplots (one for each group) showing trophic levels"""
    
    fig = plt.figure(figsize=(20, 10))  # Large figure for 4 subplots
    fig.suptitle('Hierarchical Levels (Trophic Levels) Across Groups', 
                 fontsize=18, fontweight='bold')
    
    for i, group in enumerate(groups):
        if group not in group_trophic_levels:
            continue
            
        # Create brain data for this group
        brain_data = np.zeros_like(atlas_data)
        trophic_values = group_trophic_levels[group]
        
        # Map trophic level values to brain regions
        for j, trophic_val in enumerate(trophic_values[:90]):
            if not np.isnan(trophic_val):
                region_mask = atlas_data == atlas_dict[j]
                if np.sum(region_mask) > 0:
                    brain_data[region_mask] = trophic_val
        
        # Create brain image
        trophic_brain_img = nib.Nifti1Image(brain_data, atlas_img.affine)
        
        # Create subplot
        ax = plt.subplot(2, 2, i + 1)
        
        # Plot brain
        plotting.plot_glass_brain(
            trophic_brain_img, 
            display_mode='ortho',
            colorbar=True,
            cmap='viridis',  # Good colormap for hierarchical levels
            plot_abs=False,
            vmin=vmin, 
            vmax=vmax,
            axes=ax,
            title=f'Group {group} - Hierarchical Levels'
        )
    
    plt.tight_layout()
    plt.savefig('R1/brainimagesTropic/all_groups_trophic_levels.png', dpi=300, bbox_inches='tight')
    
    plt.show()
    print("Saved combined trophic levels visualization: all_groups_trophic_levels.png")

# Function to create surface brain visualization for all groups
def create_surface_brain_plot():
    """Create surface brain plots for better visualization"""
    
    fig = plt.figure(figsize=(24, 12))
    fig.suptitle('Hierarchical Levels (Trophic Levels) - Surface View', 
                 fontsize=18, fontweight='bold')
    
    # Views to show
    views = ['lateral', 'medial']
    hemispheres = ['left', 'right']
    
    plot_idx = 1
    for group in groups:
        if group not in group_trophic_levels:
            continue
            
        # Create brain data for this group
        brain_data = np.zeros_like(atlas_data)
        trophic_values = group_trophic_levels[group]
        
        # Map trophic level values to brain regions
        for j, trophic_val in enumerate(trophic_values[:90]):
            if not np.isnan(trophic_val):
                region_mask = atlas_data == atlas_dict[j]
                if np.sum(region_mask) > 0:
                    brain_data[region_mask] = trophic_val
        
        # Create brain image
        trophic_brain_img = nib.Nifti1Image(brain_data, atlas_img.affine)
        
        # Plot lateral and medial views
        for view_idx, (view, hemi) in enumerate(zip(views, hemispheres)):
            ax = plt.subplot(4, 2, plot_idx)
            
            plotting.plot_stat_map(
                trophic_brain_img,
                view=view,
                hemisphere=hemi,
                threshold=None,  # Show all values
                cmap='viridis',
                colorbar=True if view_idx == 1 else False,  # Only show colorbar on right
                vmin=vmin,
                vmax=vmax,
                title=f'{group} - {view.title()} {hemi.title()}',
                axes=ax
            )
            plot_idx += 1
    
    plt.tight_layout()
    plt.savefig('R1/brainimagesTropic/all_groups_trophic_levels_surface.png', dpi=300, bbox_inches='tight')
    plt.savefig('R1/brainimagesTropic/all_groups_trophic_levels_surface.pdf', bbox_inches='tight')
    plt.show()
    print("Saved surface trophic levels visualization: all_groups_trophic_levels_surface.png")

# Function to create difference maps from CN baseline
def create_difference_maps():
    """Create difference maps showing changes from CN baseline"""
    
    if 'CN' not in group_trophic_levels:
        print("Warning: CN group not found, cannot create difference maps")
        return
        
    cn_baseline = group_trophic_levels['CN']
    
    fig = plt.figure(figsize=(18, 6))
    fig.suptitle('Hierarchical Level Differences from CN Baseline', 
                 fontsize=16, fontweight='bold')
    
    # Calculate differences and find min/max for consistent scaling
    diff_values = []
    for group in ['EMCI', 'LMCI', 'AD']:
        if group in group_trophic_levels:
            diff = group_trophic_levels[group] - cn_baseline
            diff_values.extend(diff)
    
    diff_vmin, diff_vmax = np.min(diff_values), np.max(diff_values)
    
    plot_idx = 1
    for group in ['EMCI', 'LMCI', 'AD']:
        if group not in group_trophic_levels:
            continue
            
        # Calculate difference from CN
        diff_data = group_trophic_levels[group] - cn_baseline
        
        # Create brain data
        brain_data = np.zeros_like(atlas_data)
        
        # Map difference values to brain regions
        for j, diff_val in enumerate(diff_data[:90]):
            if not np.isnan(diff_val):
                region_mask = atlas_data == atlas_dict[j]
                if np.sum(region_mask) > 0:
                    brain_data[region_mask] = diff_val
        
        # Create brain image
        diff_brain_img = nib.Nifti1Image(brain_data, atlas_img.affine)
        
        # Create subplot
        ax = plt.subplot(1, 3, plot_idx)
        
        # Plot brain
        plotting.plot_glass_brain(
            diff_brain_img, 
            display_mode='ortho',
            colorbar=True,
            cmap='RdBu_r',  # Red-blue colormap for differences
            plot_abs=False,
            vmin=diff_vmin, 
            vmax=diff_vmax,
            axes=ax,
            title=f'{group} - CN\n(Hierarchical Level Change)'
        )
        plot_idx += 1
    
    plt.tight_layout()
    plt.savefig('R1/brainimagesTropic/trophic_levels_differences_from_CN.png', dpi=300, bbox_inches='tight')
    plt.savefig('R1/brainimagesTropic/trophic_levels_differences_from_CN.pdf', bbox_inches='tight')
    plt.show()
    print("Saved difference maps: trophic_levels_differences_from_CN.png")

# Generate all visualizations
print("\nGenerating brain visualizations...")

# 1. All groups together (glass brain)
create_all_groups_brain_plot()



# 3. Difference maps from CN
create_difference_maps()

print("\nAll trophic level brain visualizations saved to R1/brainimages/")

# Print summary statistics
print("\n=== TROPHIC LEVEL SUMMARY ===")
print("Group\t\tMin\t\tMax\t\tMean\t\tStd")
print("-----------------------------------------------------")
for group in groups:
    if group in group_trophic_levels:
        values = group_trophic_levels[group]
        print(f"{group}\t\t{np.min(values):.3f}\t\t{np.max(values):.3f}\t\t{np.mean(values):.3f}\t\t{np.std(values):.3f}")

print("\nInterpretation:")
print("- Higher values (yellow/bright): Regions at higher trophic levels (information sinks)")
print("- Lower values (dark/purple): Regions at lower trophic levels (information sources)")
print("- Difference maps show how trophic hierarchy changes in disease progression")