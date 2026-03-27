import subprocess
from tqdm import tqdm
import multiprocessing as mp
import math
import os
import shutil
import arcpy
import pickle
import datetime

total_start_time=datetime.datetime.now()
# start_time_string=datetime.datetime.strftime(datetime.datetime.now(), '%Y_%m_%d_%H_%M_%S')


def write_list_pickle(a_list,file_path):
    assert isinstance(a_list, list), "not a list"
    assert isinstance(file_path,str), "file path not a string"
    
    # store list in binary file so 'wb' mode
    with open(file_path, 'wb') as fp:
        pickle.dump(a_list, fp)
        print('Done writing list into a binary file')


def write_dict_pickle(a_dict,file_path):
    assert isinstance(a_dict, dict), "not a dictionary"
    assert isinstance(file_path,str), "file path not a string"
    # store list in binary file so 'wb' mode
    with open(file_path, 'wb') as fp:
        pickle.dump(a_dict, fp)
        print(f'Done writing dictionary into a binary file at: {file_path}')

# Read list to memory
def read_a_pickle(file_path):
    assert isinstance(file_path,str)
    # for reading also binary mode is important
    with open(file_path, 'rb') as fp:
        n_list = pickle.load(fp)
        return n_list


# root_dir=r"D:\DEP_tim_random_flowpath_update_testing\forest\09030001"
# root_dir_list=os.listdir(root_dir)

def runner_worker(run_params_list):
    try:
        start_time=datetime.datetime.now()
        resolution=run_params_list[0]
        current_WKID=run_params_list[1]
        current_HUC_12=run_params_list[2]
        print(f"Running HUC12 {current_HUC_12} with WKID:{current_WKID} in {resolution}m resolution via subprocess")
        run_list=["python", "terrain_index_preprocessing.py", f"{resolution}", f"{current_WKID}", f"{current_HUC_12}"]
        subprocess.run(run_list)
        end_time=datetime.datetime.now()
        time_diff=end_time-start_time
        time_diff_string=str(time_diff)
        print(f"Process run time for {current_HUC_12} with WKID:{current_WKID} in {resolution}m resolution: "+time_diff_string)
        #update_progress_bar()
    except:
        print(f"an error occured on {run_params_list}")
        # errors_list.append(run_params_list)



# script_name="terrain_index_preprocessing.py"#"random_flowpath_generation.py"

# print(f"Total cpus: {os.cpu_count()}")
# print(f"CPUs in use: {cpus_to_use}")

if __name__ == '__main__':
    # errors_list=mp.Manager().list()
    pickle_dict_path=r"D:\DEP_nrcs_gully_test6\run_pickles\hucs_returned_and_dems_exist_dict_2025_01_23_11_00_26.pkl"
    run_dictionary=read_a_pickle(pickle_dict_path)
    #{1: {'26914': ['102400060304'], '26915': ['070802050807']}, 
    #                 2: {'26914': ['102100070602', '102100090406', '102400060304', '102702050101', '102702060102', '102702060805', '102702070207'],
    #                     '26915': ['070801030408', '070801050302', '070802011102', '070802050807', '071000040910', '071000070702', '071000080502', 
    #                               '071000080602', '071000080701', '071000090708', '071100060101', '071100060202', '071100060307', '071100080401', 
    #                               '071300100203', '102300010607', '102300030509', '102300031003', '102300031403', '102300050303', '102300070305', 
    #                               '102400010302', '102701030402', '102801011002', '102801011601', '110300110307']}, 
    #                 3: {'26914': ['102400060304'], 
    #                     '26915': ['070801030408', '070801050302', '070802011102', '070802050807', '071000040910', '071000070702', '071000080502', 
    #                               '071000080602', '071000080701', '071000090708', '102300010607', '102300030509', '102300031003', '102300031403', 
    #                               '102300050303', '102300070305', '102400010302']}}
    print(run_dictionary)

    flattened_run_list=[]
    

    for resolution, WKID_HUC_dict in run_dictionary.items():
        # print(resolution)
        for current_WKID, current_HUC_12s_list in WKID_HUC_dict.items():
            # print(current_WKID)
            for current_HUC_12 in current_HUC_12s_list:
                # print(current_HUC_12)
                # if current_HUC_12 in root_dir_list:
                #     print(f"HUC12 {current_HUC_12} already run, continuing")
                #     continue  
                
                # else:
                flattened_run_list.append([resolution,current_WKID,current_HUC_12])

    print(flattened_run_list)

    #test using only first ones
    # first_third=int(math.floor(len(flattened_run_list)/3))+1
    # flattened_run_list=flattened_run_list[first_third*2:]
    # print(flattened_run_list)
    
    # def update_progress_bar(_):
    #     progress_bar.update()
    
    # progress_bar = tqdm(total=len(flattened_run_list))

    # for each in flattened_run_list:
    #     runner_worker(each)
    cpus_to_use=math.floor(os.cpu_count()*(3/4))
    pool = mp.Pool(processes=cpus_to_use,maxtasksperchild=1)

    pool.map_async(func=runner_worker,iterable=flattened_run_list)#,callback=update_progress_bar)
    
    pool.close()
    pool.join()
    # print(errors_list)
    total_end_time=datetime.datetime.now()
    total_time_diff=total_end_time-total_start_time
    print("Total run time: "+str(total_time_diff))

