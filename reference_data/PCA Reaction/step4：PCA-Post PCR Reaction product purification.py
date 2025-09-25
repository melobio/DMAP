import mgi_alphatool
metadata = {
    'protocolName': 'PCA-Post PCR Reaction product purification',
    'author': 'MGIX',
    'description': 'Protocol for PCA-Post PCR Reaction product purification',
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
parser = argparse.ArgumentParser(description='Omega reaction parameter')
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

# # loading 200ul tiprack
tips200_1 = ctx.load_labware('mdk_96_filtertiprack_200ul', 5)
tips200_2 = ctx.load_labware('mdk_96_filtertiprack_200ul', 6)
tips200_3 = ctx.load_labware('mdk_96_filtertiprack_200ul', 7)


# # loading module and labware
mag_module = ctx.load_module("magneticModuleV2", 1)
mag_plate = mag_module.load_labware('biorad_96_wellplate_200ul_pcr')
plate1 = ctx.load_labware("biorad_96_wellplate_200ul_pcr", 3)
reservoir_plate = ctx.load_labware('mgi_12_reservoir_22ml', 8)

# Pipettes
right_pipette = ctx.load_pipette("p200_multi", "left")
# define liquid
# labeling liquids in wells
# PCR_1st = protocol.define_liquid(
#     name="PCR_1st",
#     description="PCR_1st",
#     display_color="#00FF00",
# )
# DNA_clean_Beads = protocol.define_liquid(
#     name="DNA_clean_Beads",
#     description="DNA_clean_Beads",
#     display_color="#00FF00",
# )
# TE_Buffer = protocol.define_liquid(
#     name="TE_Buffer",
#     description="TE_Buffer",
#     display_color="#00FF00",
# )
# Ethanol_80 = protocol.define_liquid(
#     name="Ethanol_80",
#     description="Ethanol_80",
#     display_color="#00FF00",
# )
# # loading liquid
# all_plate_well = [f"{chr(65 + i)}{j}" for j in range(1, 12 + 1) for i in range(8)]
# reservoir_plate.wells_by_name()['A1'].load_liquid(liquid=DNA_clean_Beads, volume=Beads_volume)
# reservoir_plate.wells_by_name()['A2'].load_liquid(liquid=TE_Buffer, volume=TE_Buffer_volume)
# reservoir_plate.wells_by_name()['A3'].load_liquid(liquid=Ethanol_80, volume=Ethanol_80_volume/2)
# reservoir_plate.wells_by_name()['A4'].load_liquid(liquid=Ethanol_80, volume=Ethanol_80_volume/2)
#
# use_plate_well = all_plate_well[:Sample_nums]
# for well_name in use_plate_well:
#     mag_plate.wells_by_name()[well_name].load_liquid(liquid=PCR_1st, volume=beads_volume_1st)



# 1. Transfer magnetic beads to the DNA plate, and mix the beads with the DNA solution
transfer_times = use_col_nums 
transfer_info_right1 = []
for ii in range(transfer_times):
     transfer_info_right1.append((0, ii, 45))
transfer_all(left_pipette, mgi_12_reservoir_22ml, magneticModuleV2, tips200_1,transfer_info_right1, mix_flag=1, mix_value=[20, 50])

# 2. Incubate magnetic beads with DNA for 5 minutes to allow binding
ctx.pause(300)

# 3. Engage the magnet to capture the magnetic beads
mag_module.engage(18.0)

# 4. Incubate with magnet engaged for 5 minutes to fully capture the magnetic beads
ctx.pause(300)

# 5. Discard the supernatant after the magnetic beads have been captured.
transfer_info_right2 = []
for ii in range(transfer_times):
     transfer_info_right2.append((ii, 4, 100))
transfer_all(right_pipette, mag_plate, reservoir_plate,tips200_1, transfer_info_right2)

# 6. Transfer 80% ethanol to the DNA plate to wash the magnetic beads.
transfer_info_right3 = []
for ii in range(transfer_times):
     transfer_info_right3.append((2, ii, 200))

# 7. Incubate for 30 seconds
ctx.pause(30)

# 8. Transfer the 80% ethanol after washing.
transfer_info_right4 = []
for ii in range(transfer_times):
     transfer_info_right4.append((ii, 5, 200))
transfer_all(right_pipette, mag_plate, reservoir_plate,tips200_1, transfer_info_right4)

# 9. Transfer 80% ethanol to the DNA plate to wash the magnetic beads.
transfer_info_right5 = []
for ii in range(transfer_times):
     transfer_info_right5.append((2, ii, 200))

# 10. Incubate for 30 seconds
ctx.pause(30)

# 11. Transfer the 80% ethanol after washing.
transfer_info_right6 = []
for ii in range(transfer_times):
     transfer_info_right6.append((ii, 5, 200))
transfer_all(right_pipette, mag_plate, reservoir_plate,tips200_1, transfer_info_right6)

# 12. Completely remove the residual solution
transfer_info_right7 = []
for ii in range(transfer_times):
     transfer_info_right7.append((ii, 5, 200))
transfer_all(right_pipette, mag_plate, reservoir_plate,tips200_1, transfer_info_right7)

# 13. Pause for 300 seconds
ctx.pause(300)

# 14. Disengage the magnetic
mag_module.disengage()

# 15. Pipette and mix
transfer_info_left1 = []
for ii in range(transfer_times):
    transfer_info_left1.append((1, ii, 45))
transfer_all(left_pipette, mgi_12_reservoir_22ml, magneticModuleV2, tips200_1,transfer_info_left1, mix_flag=1, mix_value=[20, 50])

# 16. Pause for 300 seconds
ctx.pause(300)

# 17. Engage the magnetic 
mag_module.engage(18.0)

# 18. Pause for 300 seconds
ctx.pause(300)

# 19. Pipette
transfer_info_right8 = []
for ii in range(transfer_times):
     transfer_info_right8.append((ii, ii, 43))

transfer_all(right_pipette, mag_plate, plate1,tips200_1, transfer_info_right8)

# 20. Disengage the magnetic
mag_module.disengage()

#Output data
json_data = ctx.export(output_json=True)
with open(output_json_path, 'w', encoding='utf-8') as f:
    f.write(json_data)
    f.close()







 
