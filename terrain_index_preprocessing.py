import arcpy
import arcpy.management
from arcpy.sa import *
import os
from os.path import join as opj
import sys
import platform
import datetime
import json
from grid_order_change_detection import grid_order_upstream_flow_cells_maximum

# connect to netid
netid = os.getlogin()
if netid == 'bkgelder':
    sys.path.append(opj('C:\\Users', netid, 'Box\\Data_Sharing\\Scripts\\basics'))
else:
    sys.path.append(opj('C:\\Users', netid, 'Box\\Scripts\\basics'))

import dem_functions2 as df

arcpy.CheckOutExtension("spatial")
# arcpy.CheckExtension()
arcpy.env.overwriteOutput = True

if not os.path.isdir('M:\\DEP'):

    cmd = "net use M: \\\\el3321-03.ae.iastate.edu\\M$"

    os.system(cmd)

run_info=sys.argv

for each in sys.argv:
    if "jupyter" in each:
        run_info=[sys.argv[0]]



start_time=datetime.datetime.strftime(datetime.datetime.now(), '%Y_%m_%d_%H_%M_%S')

if len(run_info) == 1:
    print("running from terminal")

elif len(run_info) == 4:
    print("Running from another python script")
    run_dictionary={run_info[1]:{run_info[2]:[run_info[3]]}}

else:
    print("Wrong number of sys.arv values")


#log10 times 100 integer converter
def log_int(in_tif):
    a=Log10(in_tif)
    b=Times(a, 100)
    c=Int(b)
    return c


#check the bottom left extent values to see if there is a difference between 2 rasters, return a list with float values for the differences. 
# values returned are first minus second and can be used to shift the second to match the first 
def extent_checker(first_input_raster, second_input_raster):
    first_raster_left_extent_result = arcpy.GetRasterProperties_management(first_input_raster,"LEFT")
    first_raster_left_extent = first_raster_left_extent_result.getOutput(0)
    
    first_raster_bottom_extent_result = arcpy.GetRasterProperties_management(first_input_raster,"BOTTOM")
    first_raster_bottom_extent = first_raster_bottom_extent_result.getOutput(0)
    
    second_raster_left_extent_result = arcpy.GetRasterProperties_management(second_input_raster,"LEFT")
    second_raster_left_extent = second_raster_left_extent_result.getOutput(0)
    
    second_raster_bottom_extent_result = arcpy.GetRasterProperties_management(second_input_raster,"BOTTOM")
    second_raster_bottom_extent = second_raster_bottom_extent_result.getOutput(0)

    left_shift_value = float(first_raster_left_extent) - float(second_raster_left_extent)
    bottom_shift_value = float(first_raster_bottom_extent) - float(second_raster_bottom_extent)
    return [left_shift_value,bottom_shift_value]


def calculate_indices(sd8,planform_curvature_path,flow_accumulation_path,flow_direction_path, stream_power_raster, modified_stream_power_raster, 
                    specific_contributing_area_raster, compound_topo_index_raster, cell_size, stream_power_raster_log, 
                    modified_stream_power_raster_log, specific_contributing_area_raster_log, compound_topo_index_raster_log):

    for i in [stream_power_raster, modified_stream_power_raster, specific_contributing_area_raster, compound_topo_index_raster]:
        dir_to_make = os.path.dirname(i)
        if not os.path.isdir(dir_to_make):
            os.makedirs(dir_to_make)
    
    # make sure 0 is not an error when doing log calculations
    slope_percent=Plus(sd8, 0.0001)
    slope_fraction=Divide(slope_percent, 100)

    accumulated_flow_area=Times(flow_accumulation_path , cell_size**2)
    avg_cell_distance = (cell_size + cell_size * 2**0.5)/2
    specific_contributing_area=Divide(accumulated_flow_area, avg_cell_distance)
    
    # adjust to make sure 0 is not an error when doing log calculations
    specific_contributing_area_adjusted=Plus(specific_contributing_area, 0.0001)
    specific_contributing_area_adjusted.save(specific_contributing_area_raster)
    # specific_contributing_area_log10=log_int(specific_contributing_area_adjusted)
    # specific_contributing_area_log10.save(specific_contributing_area_raster_log)

    negative_planform_curvature=Times(planform_curvature_path,-1)
    # negative_planform_curvature_adjusted=Divide(negative_planform_curvature,100)

    stream_power_index=Times(slope_fraction, specific_contributing_area_adjusted)
    stream_power_index.save(stream_power_raster)
    # stream_power_index_log10=log_int(stream_power_index)
    # stream_power_index_log10.save(stream_power_raster_log)#dir)

    #arcpy.gp.RasterCalculator_sa("Int(Log10((\"%flow_accumulation_path%\"  * 9 / 3.621 + 0.0001) * (\"%ep3m070600040608sd8.tif%\" + 0.0001)/ 100 *(\"%ep3m070600040608sd8.tif%\" + 0.0001)/ 100) * 100) ", AS2)
    stream_power_index_variant=Times(stream_power_index,slope_fraction)
    stream_power_index_variant.save(modified_stream_power_raster)
    # stream_power_index_variant_log10=log_int(stream_power_index_variant)
    # stream_power_index_variant_log10.save(modified_stream_power_raster_log)#dir)

    #arcpy.gp.RasterCalculator_sa("Int(Log10((\"%flow_accumulation_path%\" * 9  + 0.0001)* (\"%ep3m070600040608sd8.tif%\" + 0.0001) / 100 * ( - 1) * \"%planform_curvature_path%\" / 100) * 100)", CTI)
    compound_topographic_index=Times(stream_power_index,negative_planform_curvature)#_adjusted)
    compound_topographic_index.save(compound_topo_index_raster)
    # compound_topographic_index_log10=log_int(compound_topographic_index)
    # compound_topographic_index_log10.save(compound_topo_index_raster_log)#dir)

# run_dictionary={'1': {'26915': ['102901020105']}}

if __name__ == '__main__':

    for resolution, projections_dict in run_dictionary.items():
        print(f"resolution = {resolution}")
        for projection_WKID, huc12s_list in projections_dict.items():
            print(f"WKID = {projection_WKID}" )
            for huc12 in huc12s_list:
                print(f"huc12 = {huc12}")
                try:
                    class Logger(object):
                        def __init__(self):
                            self.terminal = sys.stdout
                            self.log = open(fr"D:\DEP_nrcs_gully_test6\run_logs\run_log_{projection_WKID}_{huc12}_{resolution}m_{start_time}.txt", "a")
                    
                        def write(self, message):
                            self.terminal.write(message)
                            self.log.write(message)  

                        def flush(self):
                            # this flush method is needed for python 3 compatibility.
                            # this handles the flush command by doing nothing.
                            # you might want to specify some extra behavior here.
                            pass    

                    sys.stdout = Logger()

                    ACPFyear = "2021"
                    interpType = "mnmx18"

                    nowYmd = datetime.datetime.strftime(datetime.datetime.now(), '%Y_%m_%d_%H_%M_%S')

                    locDict = df.loadVariablesDict(platform.node(), ACPFyear, huc12, projection_WKID, interpType,
                                                   int(resolution), nowYmd)
                    
                    locDictVer = df.loadVariablesDict(platform.node(), ACPFyear, huc12, projection_WKID, interpType,
                                                      int(resolution), nowYmd, 'nrcs_gully_test6')

                    processing_directory_path=opj(locDictVer["depBase"].replace("M:","D:"),"processing")
                    print(f"Processing in {processing_directory_path}")
                    
                    gdb_name=f"{huc12}.gdb"
                    
                    processing_gdb=os.path.join(processing_directory_path,gdb_name)

                    if not os.path.exists(processing_directory_path):
                        os.makedirs(processing_directory_path)
                        arcpy.management.CreateFileGDB(processing_directory_path, gdb_name)

                    elif not os.path.exists(processing_gdb):
                        arcpy.management.CreateFileGDB(processing_directory_path, f"{huc12}.gdb")

                    #set workspace and scratch to processing geodatabase
                    arcpy.env.workspace=processing_gdb
                    arcpy.env.scratchWorkspace="memory\\"

                    # Brian's defined flowpath program creates this stuff
                    d8_slope_path = locDictVer["tau_slope"].replace('M:','D:')
                    flow_direction_path = locDictVer["ag_fd"].replace('M:','D:')
                    flow_accumulation_path = locDictVer["ag_fa"].replace('M:','D:')
                    planform_curvature_path = locDictVer["ag_plan_crv"].replace('M:','D:')
                    grid_order_old_path = locDictVer["GordRaster"].replace('M:','D:')
                    go_base_split=os.path.basename(grid_order_old_path).split("_")
                    grid_order_path = os.path.join(os.path.dirname(grid_order_old_path),go_base_split[0]+f"_{resolution}m_"+go_base_split[1])
                    grid_order_change_path = grid_order_path.replace(".tif","_max_upstream_difference.tif")
                    grid_order_first_flowpath_cells = grid_order_path.replace(".tif","_first_flowpath_cells.tif")
                    #flow_accumulation_fill_difference_path = flow_accumulation_path.replace(".tif","_fill_diff.tif")
                    

                    if not os.path.exists(os.path.dirname(flow_direction_path)):
                        os.makedirs(os.path.dirname(flow_direction_path))
                    if not os.path.exists(os.path.dirname(d8_slope_path)):
                        os.makedirs(os.path.dirname(d8_slope_path))
                    if not os.path.exists(os.path.dirname(flow_accumulation_path)):
                        os.makedirs(os.path.dirname(flow_accumulation_path))
                    if not os.path.exists(os.path.dirname(planform_curvature_path)):
                        os.makedirs(os.path.dirname(planform_curvature_path))
                    if not os.path.exists(os.path.dirname(grid_order_path)):
                        os.makedirs(os.path.dirname(grid_order_path))
      

                    # These are new things to create to calculate indices        
                    stream_power_path = locDictVer["stream_power_raster"].replace('M:','D:')
                    modified_stream_power_path = locDictVer["modified_stream_power_raster"].replace('M:','D:')
                    specific_contributing_area_path = locDictVer["specific_contributing_area_raster"].replace('M:','D:')
                    compound_topo_index_path = locDictVer["compound_topo_index_raster"].replace('M:','D:')


                    if not os.path.exists(os.path.dirname(stream_power_path)):
                        os.makedirs(os.path.dirname(stream_power_path))
                    if not os.path.exists(os.path.dirname(modified_stream_power_path)):
                        os.makedirs(os.path.dirname(modified_stream_power_path))
                    if not os.path.exists(os.path.dirname(specific_contributing_area_path)):
                        os.makedirs(os.path.dirname(specific_contributing_area_path))
                    if not os.path.exists(os.path.dirname(compound_topo_index_path)):
                        os.makedirs(os.path.dirname(compound_topo_index_path))
                    

                    stream_power_log_path = stream_power_path.replace('.tif', '_log.tif')
                    modified_stream_power_log_path = modified_stream_power_path.replace('.tif', '_log.tif')
                    specific_contributing_area_log_path = specific_contributing_area_path.replace('.tif', '_log.tif')
                    compound_topographic_index_log_path = compound_topo_index_path.replace('.tif', '_log.tif')
                    
                    # pelev_dirpath=fr"M:\DEP\LiDAR_Current\elev_PLib_mnmx18\{huc12[:8]}"
                    # pelev_filename=os.path.basename(locDict['pElevFile'])

                    # minmax_DEM_raster=opj(pelev_dirpath,pelev_filename)
                    
                    # print(minmax_DEM_raster)
                    minmax_DEM_raster=locDict["pElevFile"]
                    print(minmax_DEM_raster)

                    arcpy.env.snapRaster=minmax_DEM_raster
                    arcpy.env.cellSize=minmax_DEM_raster

                    #setting up pararmeters to make sure the input files align later
                    desc_fd = arcpy.da.Describe(minmax_DEM_raster)
                    # print(desc_fd)
                    cell_size  = desc_fd['meanCellHeight'] #= resolution#                    
                    # arcpy.env.snapRaster=d8_slope_path
                    # arcpy.env.cellSize=d8_slope_path
                    
                    minmax_DEM_raster_z_meters=Divide(minmax_DEM_raster,100.0)

                    if not os.path.exists(flow_direction_path) and not os.path.exists(d8_slope_path):
                        #calculate flow direction
                        
                        pre_flow_dir=FlowDirection(minmax_DEM_raster_z_meters,force_flow="NORMAL",out_drop_raster=d8_slope_path,flow_direction_type="D8")
                        #drop sinks from flow direction
                        flow_direction=Con(pre_flow_dir,pre_flow_dir,'',"Value IN (1, 2, 4, 8, 16, 32, 64, 128)")
                        flow_direction.save(flow_direction_path)
                    elif not os.path.exists(flow_direction_path):
                        
                        pre_flow_dir=FlowDirection(minmax_DEM_raster_z_meters,force_flow="NORMAL",out_drop_raster="",flow_direction_type="D8")
                        #drop sinks from flow direction
                        flow_direction=Con(pre_flow_dir,pre_flow_dir,'',"Value IN (1, 2, 4, 8, 16, 32, 64, 128)")
                        flow_direction.save(flow_direction_path)
                    elif not os.path.exists(d8_slope_path):
                        
                        pre_flow_dir=FlowDirection(minmax_DEM_raster_z_meters,force_flow="NORMAL",out_drop_raster=d8_slope_path,flow_direction_type="D8")
                        
                    if not os.path.exists(flow_accumulation_path):
                        flow_accumulation=FlowAccumulation(flow_direction_path)
                        flow_accumulation.save(flow_accumulation_path)

                    if not os.path.exists(planform_curvature_path):
                        plan_curve=Curvature(minmax_DEM_raster_z_meters,out_plan_curve_raster=planform_curvature_path)

                    # if not os.path.exists(flow_accumulation_fill_difference_path):
                    #     filled_dem=Fill(minmax_DEM_raster_z_meters)
                    #     filled_fd=FlowDirection(filled_dem)
                    #     filled_fa=FlowAccumulation(filled_fd)
                    #     fa_diff=Minus(filled_fa,flow_accumulation_path) 
                    #     positive_fa_diff=Con(fa_diff > 0, 1)
                    #     positive_fa_diff.save(flow_accumulation_fill_difference_path)

                    if not os.path.exists(grid_order_path):
                        grid_order=StreamOrder(flow_accumulation_path,flow_direction_path)
                        grid_order.save(grid_order_path)

                    if not os.path.exists(grid_order_change_path):
                        upstream_go=grid_order_upstream_flow_cells_maximum(grid_order_path,flow_direction_path)
                        go_diff=Raster(grid_order_path)-Raster(upstream_go)
                        go_diff.save(grid_order_change_path)
                        filtered_go_diff=Con(go_diff,go_diff,'',"Value = 1")
                        go_change=Con(grid_order_path,filtered_go_diff,'',"Value > 1")
                        go_change.save(grid_order_first_flowpath_cells)

                    #checking the extents and aligning if neccessary
                    flow_direction_shift_values=extent_checker(minmax_DEM_raster,flow_direction_path)
                    flow_accumulation_shift_values=extent_checker(minmax_DEM_raster,flow_accumulation_path)
                    grid_order_shift_values=extent_checker(minmax_DEM_raster,grid_order_path)
                    planform_curvature_shift_values=extent_checker(minmax_DEM_raster,planform_curvature_path)

                    if flow_direction_shift_values[0] != 0 or flow_direction_shift_values[1] != 0:
                        shifted_flow_direction_location=flow_direction_path.replace('.tif', '_shifted.tif')
                        arcpy.management.Shift(flow_direction_path, shifted_flow_direction_location, flow_direction_shift_values[0],flow_direction_shift_values[1], d8_slope_path)
                        flow_direction_path=shifted_flow_direction_location

                    if flow_accumulation_shift_values[0] != 0 or flow_accumulation_shift_values[1] != 0:
                        shifted_flow_accumulation_location=flow_accumulation_path.replace('.tif', '_shifted.tif')
                        arcpy.management.Shift(flow_accumulation_path, shifted_flow_accumulation_location, flow_accumulation_shift_values[0],flow_accumulation_shift_values[1], d8_slope_path)
                        flow_accumulation_path=shifted_flow_accumulation_location

                    if grid_order_shift_values[0] != 0 or grid_order_shift_values[1] != 0:
                        shifted_grid_order_location=grid_order_path.replace('.tif', '_shifted.tif')
                        arcpy.management.Shift(grid_order_path, shifted_grid_order_location, grid_order_shift_values[0],grid_order_shift_values[1], d8_slope_path)
                        grid_order_path=shifted_grid_order_location

                    if planform_curvature_shift_values[0] != 0 or planform_curvature_shift_values[1] != 0:
                        shifted_planform_curvature_location=planform_curvature_path.replace('.tif', '_shifted.tif')
                        arcpy.management.Shift(planform_curvature_path, shifted_planform_curvature_location, planform_curvature_shift_values[0],planform_curvature_shift_values[1], d8_slope_path)
                        planform_curvature_path=shifted_planform_curvature_location

                    calculate_indices(d8_slope_path, planform_curvature_path, flow_accumulation_path, flow_direction_path, stream_power_path, modified_stream_power_path,
                                    specific_contributing_area_path, compound_topo_index_path, cell_size, stream_power_log_path,
                                    modified_stream_power_log_path, specific_contributing_area_log_path, compound_topographic_index_log_path)

                    arcpy.management.Delete("memory\\")

                except Exception as e:
                    print(f"error {e} on {run_dictionary}, skipping")
                    arcpy.management.Delete("memory\\")
                    continue