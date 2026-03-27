#%%
import arcpy
import os

# import shutil
import pandas as pd
# import errno
# import traceback as tb
import sys
sys.path.append(r"C:\git_repos\tsklenar\dep_utilities")
import tim_utils
from tim_utils import read_a_pickle,write_dict_pickle,write_list_pickle

base_directory=r"E:\DEP_nrcs_gully_test6"
scenario_string_list=["lower_gord_3m_buffer","3m_buffer","lower_gord",""]#
for scenario_idx,scenario_string in enumerate(scenario_string_list):
    
    print(scenario_string)
    print(f"{scenario_string} is {len(scenario_string)} characters long")
    
    if len(scenario_string) > 0:
        scenario_name=f"gullylines_success_{scenario_string}"
        scenario_dir=f"LOO_proc_{scenario_string}"
    else:
        scenario_name="gullylines_success"
        scenario_dir="LOO_proc"
    current_directory=os.path.join(base_directory,scenario_dir)
    print(current_directory)
    loop_tracker=0
    for root,dirs,filenames in os.walk(current_directory):
        loop_tracker+=1
        print(f"loop #{loop_tracker}")

        # if len(dirs) !=0:
        if root == current_directory:
            print(f"root: {root}, dirs: {dirs}, filenames: {filenames}")
            for idx,filename in enumerate(filenames):
                if ".pkl" in filename:
                    cur_filepath=os.path.join(root,filename)
                    
                    # if idx <= 1:
                    # print(idx)
                    cur_df=pd.read_pickle(cur_filepath)
                    # print(cur_df.shape[0])
                    
                    if scenario_string=="":
                        cur_method_list=cur_df.shape[0]*["basic"]
                    else:
                        cur_method_list=cur_df.shape[0]*[scenario_string]
                    # print(cur_method_list)
                    if "buffer" in scenario_string:
                        buffer_list=cur_df.shape[0]*[True]
                    else:
                        buffer_list=cur_df.shape[0]*[False]
                    if "lower_gord" in scenario_string:
                        lower_list=cur_df.shape[0]*[True]
                    else:
                        lower_list=cur_df.shape[0]*[False]
                    cur_df["method"]=pd.Categorical(cur_method_list)
                    cur_df["buffer"]=pd.Categorical(buffer_list)
                    cur_df["gord_reduced_by_1"]=pd.Categorical(lower_list)
                    # print(cur_df.shape)
                    # print(cur_df.head(20))
                    if idx <=1: 
                        cur_scenario_results_df=cur_df
                    else:#if idx < 10:
                        cur_scenario_results_df=pd.concat([cur_scenario_results_df,cur_df])#,axis=

                # print(filenames)
            print(f"scenario name: {scenario_name}")
            
            if len(scenario_name)>0:
                scenario_name="_"+scenario_name
            
            
            print(cur_scenario_results_df.shape)
            print(cur_scenario_results_df.head(20))
            results_directory=os.path.join(base_directory,"gullylines_stats_results")
            df_name=f"full_results{scenario_name}.pkl"
            csv_name=f"full_results{scenario_name}.csv"
            xl_name=f"full_results{scenario_name}.xlsx"
            df_path=os.path.join(results_directory,df_name)
            csv_path=os.path.join(results_directory,csv_name)
            xl_path=os.path.join(results_directory,xl_name)
            cur_scenario_results_df.to_pickle(df_path)
            cur_scenario_results_df.to_csv(csv_path)
            cur_scenario_results_df.to_excel(xl_path)

    if scenario_idx==0:
        full_results_df=cur_scenario_results_df
    else:
        full_results_df=pd.concat([full_results_df,cur_scenario_results_df])#,axis=
        # print(type(filenames))

results_directory=os.path.join(base_directory,"gullylines_stats_results")
df_name=f"full_results.pkl"
csv_name=f"full_results.csv"
xl_name=f"full_results.xlsx"
df_path=os.path.join(results_directory,df_name)
csv_path=os.path.join(results_directory,csv_name)
xl_path=os.path.join(results_directory,xl_name)
full_results_df.to_pickle(df_path)
full_results_df.to_csv(csv_path)
full_results_df.to_excel(xl_path)
#         for filename in filenames:
#             print(filename)
#     print(f"scenario_name is {scenario_name}")

# r'E:\DEP_nrcs_gully_test6\LOO_proc'