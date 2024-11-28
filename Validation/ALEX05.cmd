!
!-------------------------- Default Units for Model ---------------------------!
!
!
defaults units  &
   length = mm  &
   angle = deg  &
   force = newton  &
   mass = kg  &
   time = sec
!
defaults units  &
   coordinate_system_type = cartesian  &
   orientation_type = body313
!
!------------------------ Default Attributes for Model ------------------------!
!
!
defaults attributes  &
   inheritance = bottom_up  &
   icon_visibility = on  &
   grid_visibility = off  &
   size_of_icons = 50.0  &
   spacing_for_grid = 1000.0
!
!------------------------------ Adams View Model ------------------------------!
!
!
model create  &
   model_name = MODEL_1
!
view erase
!
!--------------------------------- Materials ----------------------------------!
!
!
material create  &
   material_name = .MODEL_1.steel  &
   adams_id = 1  &
   density = 7.801E-06  &
   youngs_modulus = 2.07E+05  &
   poissons_ratio = 0.29
!
!-------------------------------- Rigid Parts ---------------------------------!
!
! Create parts and their dependent markers and graphics
!
!----------------------------------- ground -----------------------------------!
!
!
! ****** Ground Part ******
!
defaults model  &
   part_name = ground
!
defaults coordinate_system  &
   default_coordinate_system = .MODEL_1.ground
!
! ****** Markers for current part ******
!
marker create  &
   marker_name = .MODEL_1.ground.R1  &
   adams_id = 4  &
   location = 150.0, -250.0, 140.0  &
   orientation = 10.0d, 20.0d, 12.0d
!
marker create  &
   marker_name = .MODEL_1.ground.R20  &
   adams_id = 7  &
   location = 202.0, -95.0, 158.0  &
   orientation = 203.0d, 14.0d, 251.0d
!
marker create  &
   marker_name = .MODEL_1.ground.R21  &
   adams_id = 9  &
   location = 202.0, -95.0, 158.0  &
   orientation = 203.0d, 14.0d, 251.0d
!
marker create  &
   marker_name = .MODEL_1.ground.R22  &
   adams_id = 11  &
   location = 202.0, -95.0, 158.0  &
   orientation = 203.0d, 14.0d, 251.0d
!
part create rigid_body mass_properties  &
   part_name = .MODEL_1.ground  &
   material_type = .MODEL_1.steel
!
part attributes  &
   part_name = .MODEL_1.ground  &
   name_visibility = off
!
!------------------------------------ SOL1 ------------------------------------!
!
!
defaults coordinate_system  &
   default_coordinate_system = .MODEL_1.ground
!
part create rigid_body name_and_position  &
   part_name = .MODEL_1.SOL1  &
   adams_id = 2  &
   location = 0.0, 0.0, 0.0  &
   orientation = 0.0d, 0.0d, 0.0d
!
defaults coordinate_system  &
   default_coordinate_system = .MODEL_1.SOL1
!
! ****** Markers for current part ******
!
marker create  &
   marker_name = .MODEL_1.SOL1.MARKER_2  &
   adams_id = 2  &
   location = -130.0, -90.0, -50.0  &
   orientation = 0.0d, 0.0d, 0.0d
!
marker create  &
   marker_name = .MODEL_1.SOL1.cm  &
   adams_id = 6  &
   location = -30.0, 10.0, 50.0  &
   orientation = 30.0d, 25.0d, 55.0d
!
marker create  &
   marker_name = .MODEL_1.SOL1.RP1  &
   adams_id = 5  &
   location = 150.0, -250.0, 140.0  &
   orientation = 10.0d, 20.0d, 12.0d
!
marker create  &
   marker_name = .MODEL_1.SOL1.RP120  &
   adams_id = 8  &
   location = 202.0, -95.0, 158.0  &
   orientation = 203.0d, 14.0d, 251.0d
!
marker create  &
   marker_name = .MODEL_1.SOL1.RP121  &
   adams_id = 10  &
   location = 202.0, -95.0, 158.0  &
   orientation = 203.0d, 14.0d, 251.0d
!
marker create  &
   marker_name = .MODEL_1.SOL1.R_P122  &
   adams_id = 12  &
   location = 202.0, -95.0, 158.0  &
   orientation = 203.0d, 14.0d, 251.0d
!
marker create  &
   marker_name = .MODEL_1.SOL1.R_P123  &
   adams_id = 13  &
   location = 202.0, -95.0, 358.0  &
   orientation = 203.0d, 14.0d, 251.0d
!
marker attributes  &
   marker_name = .MODEL_1.SOL1.R_P123  &
   visibility = on
!
part create rigid_body mass_properties  &
   part_name = .MODEL_1.SOL1  &
   mass = 1.0  &
   center_of_mass_marker = .MODEL_1.SOL1.cm  &
   ixx = 1.6666666667E+04  &
   iyy = 1.6666666667E+04  &
   izz = 1.6666666667E+04  &
   ixy = 0.0  &
   izx = 0.0  &
   iyz = 0.0
!
! ****** Graphics for current part ******
!
geometry create shape block  &
   block_name = .MODEL_1.SOL1.BOX_1  &
   adams_id = 1  &
   corner_marker = .MODEL_1.SOL1.MARKER_2  &
   diag_corner_coords = 200.0, 200.0, 200.0
!
part attributes  &
   part_name = .MODEL_1.SOL1  &
   color = RED  &
   name_visibility = off
!
!------------------------------------ SOL2 ------------------------------------!
!
!
defaults coordinate_system  &
   default_coordinate_system = .MODEL_1.ground
!
part create rigid_body name_and_position  &
   part_name = .MODEL_1.SOL2  &
   adams_id = 3  &
   location = 0.0, 0.0, 0.0  &
   orientation = 0.0d, 0.0d, 0.0d
!
defaults coordinate_system  &
   default_coordinate_system = .MODEL_1.SOL2
!
! ****** Markers for current part ******
!
marker create  &
   marker_name = .MODEL_1.SOL2.Marker_XX  &
   adams_id = 14  &
   location = -50.0, -150.0, 150.0  &
   orientation = 0.0d, 0.0d, 0.0d
!
marker create  &
   marker_name = .MODEL_1.SOL2.cm  &
   adams_id = 6  &
   location = 50.0, -50.0, 250.0  &
   orientation = 10.0d, 28.0d, 341.0d
!
marker create  &
   marker_name = .MODEL_1.SOL2.RP220  &
   adams_id = 17  &
   location = -120.0, -80.0, 100.0  &
   orientation = 319.0d, 33.0d, 16.0d
!
marker create  &
   marker_name = .MODEL_1.SOL2.RP221  &
   adams_id = 18  &
   location = -120.0, -80.0, 100.0  &
   orientation = 319.0d, 33.0d, 16.0d
!
marker create  &
   marker_name = .MODEL_1.SOL2.R_P222  &
   adams_id = 19  &
   location = -120.0, -80.0, 100.0  &
   orientation = 319.0d, 33.0d, 16.0d
!
marker create  &
   marker_name = .MODEL_1.SOL2.R_P223  &
   adams_id = 20  &
   location = -120.0, -80.0, 100.0  &
   orientation = 319.0d, 33.0d, 16.0d
!
marker attributes  &
   marker_name = .MODEL_1.SOL2.R_P223  &
   visibility = on
!
part create rigid_body mass_properties  &
   part_name = .MODEL_1.SOL2  &
   mass = 1.2  &
   center_of_mass_marker = .MODEL_1.SOL2.cm  &
   ixx = 1.6666666667E-05  &
   iyy = 1.6666666667E-05  &
   izz = 1.6666666667E-05  &
   ixy = 0.0  &
   izx = 0.0  &
   iyz = 0.0
!
! ****** Graphics for current part ******
!
geometry create shape block  &
   block_name = .MODEL_1.SOL2.BOX_1  &
   adams_id = 3  &
   corner_marker = .MODEL_1.SOL2.Marker_XX  &
   diag_corner_coords = 200.0, 200.0, 200.0
!
part attributes  &
   part_name = .MODEL_1.SOL2  &
   color = RED  &
   name_visibility = off
!
!----------------------------------- Joints -----------------------------------!
!
!
constraint create joint fixed  &
   joint_name = .MODEL_1.Encastrement_Inter_2  &
   adams_id = 1  &
   i_marker_name = .MODEL_1.ground.R20  &
   j_marker_name = .MODEL_1.SOL1.RP120
!
constraint attributes  &
   constraint_name = .MODEL_1.Encastrement_Inter_2  &
   active = off  &
   name_visibility = off
!
constraint create joint spherical  &
   joint_name = .MODEL_1.Rotule_Inter_2  &
   adams_id = 2  &
   i_marker_name = .MODEL_1.ground.R21  &
   j_marker_name = .MODEL_1.SOL1.RP121
!
constraint attributes  &
   constraint_name = .MODEL_1.Rotule_Inter_2  &
   active = off  &
   name_visibility = off
!
constraint create joint revolute  &
   joint_name = .MODEL_1.Pivot_Inter_2  &
   adams_id = 3  &
   i_marker_name = .MODEL_1.ground.R22  &
   j_marker_name = .MODEL_1.SOL1.R_P122
!
constraint attributes  &
   constraint_name = .MODEL_1.Pivot_Inter_2  &
   active = off  &
   name_visibility = off
!
!----------------------------------- Forces -----------------------------------!
!
!
force create element_like bushing  &
   bushing_name = .MODEL_1.BUSHING_1  &
   adams_id = 1  &
   i_marker_name = .MODEL_1.ground.R1  &
   j_marker_name = .MODEL_1.SOL1.RP1  &
   damping = 10.0, 10.0, 10.0  &
   stiffness = 200.0, 200.0, 200.0  &
   force_preload = 0.0, 0.0, 0.0  &
   tdamping = 10.0, 10.0, 10.0  &
   tstiffness = 200.0, 200.0, 200.0  &
   torque_preload = 0.0, 0.0, 0.0
!
!----------------------------------- Gcons ------------------------------------!
!
!
constraint create general_constraint  &
   general_constraint_name = .MODEL_1.GCON_1  &
   adams_id = 1  &
   i_marker_name = .MODEL_1.SOL1.R_P123
!
constraint attributes  &
   constraint_name = .MODEL_1.GCON_1  &
   color = WHITE  &
   visibility = on  &
   name_visibility = on  &
   size_of_icons = 100.0
!
!----------------------------- Simulation Scripts -----------------------------!
!
!
simulation script create  &
   sim_script_name = .MODEL_1.Last_Sim  &
   commands =   &
              "simulation single_run transient type=auto_select initial_static=no end_time=5.0 number_of_steps=500 model_name=.MODEL_1"
!
!------------------------------ Dynamic Graphics ------------------------------!
!
!
defaults coordinate_system  &
   default_coordinate_system = .MODEL_1.ground
!
geometry create shape force  &
   force_name = .MODEL_1.BUSHING_1_force_graphic_1  &
   adams_id = 2  &
   force_element_name = .MODEL_1.BUSHING_1  &
   applied_at_marker_name = .MODEL_1.ground.R1
!
!---------------------------------- Accgrav -----------------------------------!
!
!
force create body gravitational  &
   gravity_field_name = gravity  &
   x_component_gravity = 0.0  &
   y_component_gravity = 0.0  &
   z_component_gravity = -9806.65
!
!----------------------------- Analysis settings ------------------------------!
!
!
!---------------------------------- Measures ----------------------------------!
!
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_1_FX01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_1  &
   characteristic = element_force  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_1_FX01  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_1_FY01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_1  &
   characteristic = element_force  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_1_FY01  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_1_FZ01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_1  &
   characteristic = element_force  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_1_FZ01  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_1_MX01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_1  &
   characteristic = element_torque  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_1_MX01  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_1_MY01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_1  &
   characteristic = element_torque  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_1_MY01  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_1_MZ01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_1  &
   characteristic = element_torque  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_1_MZ01  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Rotule_Inter_2_FX011  &
   from_first = yes  &
   object = .MODEL_1.Rotule_Inter_2  &
   characteristic = element_force  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Rotule_Inter_2_FX011  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Rotule_Inter_2_FY011  &
   from_first = yes  &
   object = .MODEL_1.Rotule_Inter_2  &
   characteristic = element_force  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Rotule_Inter_2_FY011  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Rotule_Inter_2_FZ011  &
   from_first = yes  &
   object = .MODEL_1.Rotule_Inter_2  &
   characteristic = element_force  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Rotule_Inter_2_FZ011  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_2_FX010  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_2  &
   characteristic = element_force  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_2_FX010  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_2_FY010  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_2  &
   characteristic = element_force  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_2_FY010  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_2_FZ010  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_2  &
   characteristic = element_force  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_2_FZ010  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_2_MX010  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_2  &
   characteristic = element_torque  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_2_MX010  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_2_MY010  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_2  &
   characteristic = element_torque  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_2_MY010  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_2_MZ010  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_2  &
   characteristic = element_torque  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_2_MZ010  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_2_FX012  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_2  &
   characteristic = element_force  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_2_FX012  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_2_FY012  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_2  &
   characteristic = element_force  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_2_FY012  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_2_FZ012  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_2  &
   characteristic = element_force  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_2_FZ012  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_2_MX012  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_2  &
   characteristic = element_torque  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_2_MX012  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_2_MY012  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_2  &
   characteristic = element_torque  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_2_MY012  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_2_MZ012  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_2  &
   characteristic = element_torque  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_2_MZ012  &
   active = off  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_X1  &
   point = .MODEL_1.SOL1.cm  &
   characteristic = translational_displacement  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_X1  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_Y1  &
   point = .MODEL_1.SOL1.cm  &
   characteristic = translational_displacement  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_Y1  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_Z1  &
   point = .MODEL_1.SOL1.cm  &
   characteristic = translational_displacement  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_Z1  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_DX1  &
   point = .MODEL_1.SOL1.cm  &
   characteristic = translational_velocity  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_DX1  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_DY1  &
   point = .MODEL_1.SOL1.cm  &
   characteristic = translational_velocity  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_DY1  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_DZ1  &
   point = .MODEL_1.SOL1.cm  &
   characteristic = translational_velocity  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_DZ1  &
   color = WHITE
!
!---------------------------- Function definitions ----------------------------!
!
!
constraint modify general_constraint  &
   general_constraint_name = .MODEL_1.GCON_1  &
   function = "DM( .MODEL_1.SOL1.R_P123, .MODEL_1.ground.R20)-200"
!
!--------------------------- Expression definitions ---------------------------!
!
!
defaults coordinate_system  &
   default_coordinate_system = ground
!
geometry modify shape force  &
   force_name = .MODEL_1.BUSHING_1_force_graphic_1  &
   applied_at_marker_name = (.MODEL_1.BUSHING_1.i)
!
model display  &
   model_name = MODEL_1
