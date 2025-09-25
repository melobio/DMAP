import mgi_alphatool
ctx = mgi_alphatool.init('alphatool')
import mgi_alphatool
metadata = {
    'protocolName': 'PCA-Error correction-PostPCR',
    'author': 'MGIX',
    'description': 'Protocol for PCA-Error correction-PostPCR',
    'apiLevel': '2.14'
}
ctx = mgi_alphatool.init('alphatool')

#Liquid handling function
def transfer_all(pipette, source_plate, dest_plate, tips,transfer_info,mix_flag = 0,mix_value =[]):
    """
    General function for transferring samples
    Args:
    - pipette: The pipette used for liquid transfer
    - source_plate: Source plate
    - dest_plate: Destination plate
    - transfer_info: List containing transfer information; each element is a tuple (source_column, destination_column, volume)
    - mix_value: Mixing parameters as a list [number_of_mix_cycles, mix_volume]
    """
    for source_col, dest_col, volume in transfer_info:
        temp_source = source_plate[source_col]
        temp_dest = dest_plate[dest_col]
        if mix_flag == 1:
            pipette.transfer(volume, temp_source, temp_dest, tips, use_new_tip='always')
            pipette.mix(mix_value[0], mix_value[1], temp_dest, tips, use_new_tip='never')
        else:
            pipette.transfer(volume, temp_source, temp_dest,tips,  use_new_tip='always')
    pipette.drop_tip()


import argparse
parser = argparse.ArgumentParser(description='PCA reaction parameter')
parser.add_argument('--output_json_path', help='the path of output file')
args = parser.parse_args()
output_json_path = args.output_json_path

Sample_nums = 16
# Beads_volume = input_DNA_Beads_volume
# TE_Buffer_volume = input_TE_Buffer_volume
# Ethanol_80_volume = input_Ethanol_80_volume
use_col_nums = int(Sample_nums/8)
if Sample_nums%8 !=0:
    use_col_nums = use_col_nums+1

# loading 50ul tiprack
tips50_1 = ctx.load_labware('mdk_96_filtertiprack_50ul', 5)
tips50_2 = ctx.load_labware('mdk_96_filtertiprack_50ul', 6)
tips50_3 = ctx.load_labware('mdk_96_filtertiprack_50ul', 7)

# loading module and labware
mag_module = ctx.load_module("magneticModuleV2", 1)
mag_plate = mag_module.load_labware('biorad_96_wellplate_200ul_pcr')
plate1 = ctx.load_labware("biorad_96_wellplate_200ul_pcr", 3)
reservoir_plate = ctx.load_labware('mgi_12_reservoir_22ml', 8)

#Execute command
# 1. Set the temperature module to 4°C and pause until the set temperature is reached
stemp_module.set_temp(4, wait_for_temp=True)
 
# 2. Pre-cooling completed. Ensure the lid is open.
thermocycler_module.open_lid()
thermocycler_module.set_block_temp(4)
 
# 3. define liquid
# labeling liquid
# labeling liquids in wells
 PCR_product_sample = protocol.define_liquid(
     name="PCR_product_sample",
     description="PCR_product_sample",
     display_color="#00FF00",
 )
 T7_Buffer = protocol.define_liquid(
     name="5X T7 Buffer",
     description="5X T7 Buffer",
     display_color="#00FF00",
)
 T7_enzyme_MIX = protocol.define_liquid(
     name="T7_enzyme_MIX",
     description="T7_enzyme_MIX",
     display_color="#00FF00",
 )
 Post-PCR-primer-mix= protocol.define_liquid(
     name="Post-PCR-primer-mix",
     description="Post-PCR-primer-mix",
     display_color="#00FF00",
 )
 Post-PCR-mix = protocol.define_liquid(
     name="Post-PCR-mix",
     description="Post-PCR-mix",
     display_color="#00FF00",
 )

# loading liquid
 all_plate_well = [f"{chr(65 + i)}{j}" for j in range(1, 12 + 1) for i in range(8)]

 liquid_list = calculate_liquid(Sample_nums,MIX_volume)
 for ii in range(8):
     well_name = all_plate_well[ii]
     temp_plate.wells_by_name()[well_name].load_liquid(liquid=PCR_MIX, volume=liquid_list[ii])

 use_plate_well = all_plate_well[:Sample_nums]
 for well_name in use_plate_well:
     plate1.wells_by_name()[well_name].load_liquid(liquid=sample, volume=Single_sample_volume)
     
# 4. transfer oligo_sample into pcr plate
 # PCA purification product
 transfer_times = use_col_nums
 transfer_info_left1 = []
 for ii in range(transfer_times):
     transfer_info_left1.append((0, ii, 36))

 transfer_all(left_pipette, temp_plate, thermocycler_plate, tips50_1,transfer_info_left1, mix_flag=1, mix_value=[2, 20])
 # 5X T7 reaction buffer
 transfer_info_left2 = []
 for ii in range(transfer_times):
     transfer_info_left2.append((1, ii, 9))
 transfer_all(left_pipette, temp_plate, thermocycler_plate,tips50_1, transfer_info_left2, mix_flag=1, mix_value=[2, 20])
 
# 5. Annealing of PCA DNA Products
 thermocycler_module.close_lid()
 thermocycler_module.set_lid_temp(105.0)
 steps1 = [{'celsius': 95, 'seconds': 300}, {'celsius': 4, 'seconds': 300},
          {'celsius': 37, 'seconds': 300},{'celsius': 4, 'seconds': 300}]
 thermocycler_module.run(steps=steps1, cycle=1, volume=45)
 thermocycler_module.set_block_temp(4)
 thermocycler_module.open_lid()
 thermocycler_module.disengage_lid()
 
# 6. transfer annealing of PCA DNA Products into new pcr tube
 transfer_times = use_col_nums
 transfer_info_left3 = []
 for ii in range(transfer_times):
     transfer_info_left3.append((ii, ii+1, 10))
 transfer_all(left_pipette, thermocycler_plate, thermocycler_plate, tips50_1,transfer_info_left1, mix_flag=0)

# 7. Transfer T7_enzyme_MIX
 transfer_info_left4 = []
 for ii in range(transfer_times):
     transfer_info_left4.append((2, ii+1, 10))
 transfer_all(left_pipette, temp_plate, thermocycler_plate,tips50_1, transfer_info_left2, mix_flag=1, mix_value=[5, 10])

# 8. T7 Enzyme correct reaction
 thermocycler_module.close_lid()
 thermocycler_module.set_lid_temp(105.0)
 steps2 = [{'celsius': 37, 'seconds': 1200}, {'celsius': 4, 'seconds': 300},
           {'celsius': 37, 'seconds': 300},{'celsius': 4, 'seconds': 300}]
 thermocycler_module.run(steps=steps2, cycle=1, volume=64)
 thermocycler_module.set_block_temp(4)
 thermocycler_module.open_lid()
 thermocycler_module.disengage_lid()

# 9. Transfer the T7 corrected Product
 transfer_info_left7 = []
 for ii in range(transfer_times):
     transfer_info_left7.append((ii+2, ii+3, 5))
 transfer_all(left_pipette, thermocycler_plate, thermocycler_plate, tips50_1,transfer_info_left1, mix_flag=1, mix_value=[2, 20]
 )

# 10. Transfer Post-PCR primer mix
 transfer_info_left8 = []
 for ii in range(transfer_times):
     transfer_info_left8.append((1, ii+3, 7.5))
 transfer_all(left_pipette, biorad_96_wellplate_200ul_pcr, thermocycler_plate, tips50_1,transfer_info_left1, mix_flag=1, mix_value=[2, 20]
)

# 11. Transfer Post-PCR mix
 transfer_info_left9 = []
 for ii in range(transfer_times):
     transfer_info_left9.append((3, ii+3, 12.5))
 transfer_all(left_pipette, temp_plate, thermocycler_plate, tips50_1,transfer_info_left1, mix_flag=1, mix_value=[2, 20]
 )

# 12. Post-PCR reaction
 thermocycler_module.close_lid()
 thermocycler_module.set_lid_temp(105.0)
 steps1 = [{'celsius': 98, 'seconds': 30}]
 steps2 = [{'celsius': 98, 'seconds': 10},{'celsius': 58, 'seconds': 5},{'celsius': 72, 'seconds': 10}]
 steps = [{'celsius': 72, 'seconds': 60},{'celsius': 4, 'seconds': 60}]
 thermocycler_module.run(steps=steps1, cycle=1, volume=25)
 thermocycler_module.run(steps=steps2, cycle=30, volume=25)
 thermocycler_module.run(steps=steps3, cycle=1, volume=25)
 thermocycler_module.set_block_temp(4)
 thermocycler_module.open_lid()
 thermocycler_module.disengage_lid()

# Output data
 json_data = ctx.export(output_json=True)
 with open(output_json_path, 'w', encoding='utf-8') as f:
     f.write(json_data)
     f.close()