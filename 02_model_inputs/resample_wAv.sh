# Resample as weighted average using GDAL warp
# (original: https://github.com/sussesu/Model_Tmt_evaluation/blob/main/gdal_commands/resample_wAv.sh)
#
# - Format to match the model input:
#   * 0.5 degree grid (extent taken from Moreno data but with full degrees)
#   * lat/lon from grid center (.25 or .75)
#
# - Requirements
#   * Keep the same European level age distribution
#   * Keep grid cells summing up to 1
#
#  --> use a weighted average of the original grid cells

module load geoconda # load module with GDAL tools in CSC Puhti cluster 

#cd /Users/suvantss/Documents/ForMMI/ForMMI_model/data/Moreno_data/update_pucher
cd /scratch/project_2008416/Model_Tmt_evaluation/data/update_pucher/Age

# outdir="../resample_05_degree_update"
outdir="../Age_pucher_resample_05degree"

# for f in perc_age*.tif; do
for f in agecl_*_perc.tif; do
  echo Input $f
  gdalwarp -s_srs EPSG:3035 -t_srs EPSG:4326 -r average -of GTiff -te -11 34 35 72 -tr 0.5 0.5 $f $outdir/$f
  echo Output $outdir/$f
done