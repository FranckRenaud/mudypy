!
!-------------------------- Default Units for Model ---------------------------!
!
!
defaults units  &
   length = meter  &
   angle = rad  &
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
   size_of_icons = 5.0E-02  &
   spacing_for_grid = 1.0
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
   density = 7801.0  &
   youngs_modulus = 2.07E+11  &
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
   location = 0.15, -0.25, 0.14  &
   orientation = 0.1745329252, 0.3490658504, 0.2094395102
!
marker create  &
   marker_name = .MODEL_1.ground.R20  &
   adams_id = 7  &
   location = 0.202, -9.5E-02, 0.158  &
   orientation = 3.5430183815, 0.2443460953, 4.3807764225
!
marker create  &
   marker_name = .MODEL_1.ground.R21  &
   adams_id = 9  &
   location = 0.202, -9.5E-02, 0.158  &
   orientation = 3.5430183815, 0.2443460953, 4.3807764225
!
marker create  &
   marker_name = .MODEL_1.ground.R22  &
   adams_id = 11  &
   location = 0.202, -9.5E-02, 0.158  &
   orientation = 3.5430183815, 0.2443460953, 4.3807764225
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
   orientation = 0.0, 0.0, 0.0
!
defaults coordinate_system  &
   default_coordinate_system = .MODEL_1.SOL1
!
! ****** Markers for current part ******
!
marker create  &
   marker_name = .MODEL_1.SOL1.MARKER_2  &
   adams_id = 2  &
   location = -0.13, -9.0E-02, -5.0E-02  &
   orientation = 0.0, 0.0, 0.0
!
marker create  &
   marker_name = .MODEL_1.SOL1.cm  &
   adams_id = 6  &
   location = -3.0E-02, 1.0E-02, 5.0E-02  &
   orientation = 0.5235987756, 0.436332313, 0.9599310886
!
marker create  &
   marker_name = .MODEL_1.SOL1.RP1  &
   adams_id = 5  &
   location = 0.15, -0.25, 0.14  &
   orientation = 0.1745329252, 0.3490658504, 0.2094395102
!
marker create  &
   marker_name = .MODEL_1.SOL1.RP120  &
   adams_id = 8  &
   location = 0.202, -9.5E-02, 0.158  &
   orientation = 3.5430183815, 0.2443460953, 4.3807764225
!
marker create  &
   marker_name = .MODEL_1.SOL1.RP121  &
   adams_id = 10  &
   location = 0.202, -9.5E-02, 0.158  &
   orientation = 3.5430183815, 0.2443460953, 4.3807764225
!
marker create  &
   marker_name = .MODEL_1.SOL1.R_P122  &
   adams_id = 12  &
   location = 0.202, -9.5E-02, 0.158  &
   orientation = 3.5430183815, 0.2443460953, 4.3807764225
!
marker create  &
   marker_name = .MODEL_1.SOL1.R_P123  &
   adams_id = 13  &
   location = 0.202, -9.5E-02, 0.358  &
   orientation = 3.5430183815, 0.2443460953, 4.3807764225
!
marker attributes  &
   marker_name = .MODEL_1.SOL1.R_P123  &
   visibility = on
!
marker create  &
   marker_name = .MODEL_1.SOL1.RP2  &
   adams_id = 15  &
   location = 0.1, 0.2, 0.5  &
   orientation = 6.108652382, 0.7853981634, 5.7421332391
!
marker create  &
   marker_name = .MODEL_1.SOL1.R_P140  &
   adams_id = 17  &
   location = -0.12, -8.0E-02, 0.1  &
   orientation = 5.5676003139, 0.5759586532, 6.0039326269
!
marker create  &
   marker_name = .MODEL_1.SOL1.R_P141  &
   adams_id = 19  &
   location = -0.12, -8.0E-02, 0.1  &
   orientation = 5.5676003139, 0.5759586532, 6.0039326269
!
marker create  &
   marker_name = .MODEL_1.SOL1.R_P142  &
   adams_id = 21  &
   location = -0.12, -8.0E-02, 0.1  &
   orientation = 5.5676003139, 0.5759586532, 6.0039326269
!
marker create  &
   marker_name = .MODEL_1.SOL1.R_P143  &
   adams_id = 23  &
   location = -0.12, -8.0E-02, 0.3  &
   orientation = 5.5676003139, 0.5759586532, 6.0039326269
!
part create rigid_body mass_properties  &
   part_name = .MODEL_1.SOL1  &
   mass = 1.0  &
   center_of_mass_marker = .MODEL_1.SOL1.cm  &
   ixx = 1.6666666667E-02  &
   iyy = 1.6666666667E-02  &
   izz = 1.6666666667E-02  &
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
   diag_corner_coords = 0.2, 0.2, 0.2
!
part attributes  &
   part_name = .MODEL_1.SOL1  &
   color = RED  &
   name_visibility = off
!
!----------------------------------- SOL_2 ------------------------------------!
!
!
defaults coordinate_system  &
   default_coordinate_system = .MODEL_1.ground
!
part create rigid_body name_and_position  &
   part_name = .MODEL_1.SOL_2  &
   adams_id = 3  &
   location = 0.0, 0.0, 0.0  &
   orientation = 0.0, 0.0, 0.0
!
defaults coordinate_system  &
   default_coordinate_system = .MODEL_1.SOL_2
!
! ****** Markers for current part ******
!
marker create  &
   marker_name = .MODEL_1.SOL_2.MARKER_14  &
   adams_id = 14  &
   location = -0.1, 0.0, 0.1  &
   orientation = 0.0, 0.0, 0.0
!
marker create  &
   marker_name = .MODEL_1.SOL_2.cm  &
   adams_id = 24  &
   location = 0.0, -0.1, 0.2  &
   orientation = 0.1745329252, 0.4886921906, 5.9515727493
!
marker create  &
   marker_name = .MODEL_1.SOL_2.RP2_  &
   adams_id = 16  &
   location = 0.1, 0.2, 0.5  &
   orientation = 6.108652382, 0.7853981634, 5.7421332391
!
marker create  &
   marker_name = .MODEL_1.SOL_2.R_P220  &
   adams_id = 18  &
   location = -0.12, -8.0E-02, 0.1  &
   orientation = 5.5676003139, 0.5759586532, 6.0039326269
!
marker create  &
   marker_name = .MODEL_1.SOL_2.R_P221  &
   adams_id = 20  &
   location = -0.12, -8.0E-02, 0.1  &
   orientation = 5.5676003139, 0.5759586532, 6.0039326269
!
marker create  &
   marker_name = .MODEL_1.SOL_2.R_P222  &
   adams_id = 22  &
   location = -0.12, -8.0E-02, 0.1  &
   orientation = 5.5676003139, 0.5759586532, 6.0039326269
!
part create rigid_body mass_properties  &
   part_name = .MODEL_1.SOL_2  &
   mass = 1.2  &
   center_of_mass_marker = .MODEL_1.SOL_2.cm  &
   ixx = 2.0E-02  &
   iyy = 2.0E-02  &
   izz = 2.0E-02  &
   ixy = 0.0  &
   izx = 0.0  &
   iyz = 0.0
!
! ****** Graphics for current part ******
!
geometry create shape block  &
   block_name = .MODEL_1.SOL_2.BOX_3  &
   adams_id = 3  &
   corner_marker = .MODEL_1.SOL_2.MARKER_14  &
   diag_corner_coords = 0.2, -0.2, 0.2
!
part attributes  &
   part_name = .MODEL_1.SOL_2  &
   active = off  &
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
constraint create joint fixed  &
   joint_name = .MODEL_1.Encastrement_Inter_4  &
   adams_id = 4  &
   i_marker_name = .MODEL_1.SOL1.R_P140  &
   j_marker_name = .MODEL_1.SOL_2.R_P220
!
constraint attributes  &
   constraint_name = .MODEL_1.Encastrement_Inter_4  &
   active = off  &
   name_visibility = off
!
constraint create joint spherical  &
   joint_name = .MODEL_1.Rotule_Inter_4  &
   adams_id = 5  &
   i_marker_name = .MODEL_1.SOL1.R_P141  &
   j_marker_name = .MODEL_1.SOL_2.R_P221
!
constraint attributes  &
   constraint_name = .MODEL_1.Rotule_Inter_4  &
   active = off  &
   name_visibility = off
!
constraint create joint revolute  &
   joint_name = .MODEL_1.Pivot_Inter_4  &
   adams_id = 6  &
   i_marker_name = .MODEL_1.SOL1.R_P142  &
   j_marker_name = .MODEL_1.SOL_2.R_P222
!
constraint attributes  &
   constraint_name = .MODEL_1.Pivot_Inter_4  &
   active = off  &
   name_visibility = off
!
!----------------------------------- Forces -----------------------------------!
!
!
force create element_like bushing  &
   bushing_name = .MODEL_1.BUSHING_Inter_1  &
   adams_id = 1  &
   i_marker_name = .MODEL_1.ground.R1  &
   j_marker_name = .MODEL_1.SOL1.RP1  &
   damping = 10.0, 10.0, 10.0  &
   stiffness = 200.0, 200.0, 200.0  &
   force_preload = 0.0, 0.0, 0.0  &
   tdamping = 0.5, 0.5, 0.5  &
   tstiffness = 0.0, 0.0, 0.0  &
   torque_preload = 0.0, 0.0, 0.0
!
force attributes  &
   force_name = .MODEL_1.BUSHING_Inter_1  &
   active = off
!
force create element_like bushing  &
   bushing_name = .MODEL_1.BUSHING_Inter_2  &
   adams_id = 2  &
   i_marker_name = .MODEL_1.SOL1.RP2  &
   j_marker_name = .MODEL_1.SOL_2.RP2_  &
   damping = 10.0, 10.0, 10.0  &
   stiffness = 200.0, 200.0, 200.0  &
   force_preload = 0.0, 0.0, 0.0  &
   tdamping = 0.5, 0.5, 0.5  &
   tstiffness = 0.0, 0.0, 0.0  &
   torque_preload = 0.0, 0.0, 0.0
!
force attributes  &
   force_name = .MODEL_1.BUSHING_Inter_2  &
   active = off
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
   active = off  &
   color = WHITE  &
   visibility = on  &
   name_visibility = on  &
   size_of_icons = 0.1
!
constraint create general_constraint  &
   general_constraint_name = .MODEL_1.GCON_2  &
   adams_id = 2
!
constraint attributes  &
   constraint_name = .MODEL_1.GCON_2  &
   active = off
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
   force_element_name = .MODEL_1.BUSHING_Inter_1  &
   applied_at_marker_name = .MODEL_1.ground.R1
!
geometry attributes  &
   geometry_name = .MODEL_1.BUSHING_1_force_graphic_1  &
   active = off
!
geometry create shape force  &
   force_name = .MODEL_1.BUSHING_2_force_graphic_1  &
   adams_id = 4  &
   force_element_name = .MODEL_1.BUSHING_Inter_2  &
   applied_at_marker_name = .MODEL_1.SOL1.RP2
!
geometry attributes  &
   geometry_name = .MODEL_1.BUSHING_2_force_graphic_1  &
   active = off
!
!---------------------------------- Accgrav -----------------------------------!
!
!
force create body gravitational  &
   gravity_field_name = gravity  &
   x_component_gravity = 0.0  &
   y_component_gravity = 0.0  &
   z_component_gravity = -9.81
!
!----------------------------- Analysis settings ------------------------------!
!
!
!---------------------------------- Measures ----------------------------------!
!
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_1_FX01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_1  &
   characteristic = element_force  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_1_FX01  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_1_FY01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_1  &
   characteristic = element_force  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_1_FY01  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_1_FZ01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_1  &
   characteristic = element_force  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_1_FZ01  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_1_MX01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_1  &
   characteristic = element_torque  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_1_MX01  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_1_MY01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_1  &
   characteristic = element_torque  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_1_MY01  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_1_MZ01  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_1  &
   characteristic = element_torque  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_1_MZ01  &
   active = off  &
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
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_2_FX12  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_2  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_2_FX12  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_2_FY12  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_2  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_2_FY12  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_2_FZ12  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_2  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_2_FZ12  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_2_MX12  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_2  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_torque  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_2_MX12  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_2_MY12  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_2  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_torque  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_2_MY12  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.BUSHING_Inter_2_MZ12  &
   from_first = yes  &
   object = .MODEL_1.BUSHING_Inter_2  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_torque  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.BUSHING_Inter_2_MZ12  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_4_FX120  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_4_FX120  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_4_FY120  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_4_FY120  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_4_FZ120  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_4_FZ120  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_4_MX120  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_torque  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_4_MX120  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_4_MY120  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_torque  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_4_MY120  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Encastrement_Inter_4_MZ120  &
   from_first = yes  &
   object = .MODEL_1.Encastrement_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_torque  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Encastrement_Inter_4_MZ120  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Rotule_Inter_4_FX121  &
   from_first = yes  &
   object = .MODEL_1.Rotule_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Rotule_Inter_4_FX121  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Rotule_Inter_4_FY121  &
   from_first = yes  &
   object = .MODEL_1.Rotule_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Rotule_Inter_4_FY121  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Rotule_Inter_4_FZ121  &
   from_first = yes  &
   object = .MODEL_1.Rotule_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Rotule_Inter_4_FZ121  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_4_FX122  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_4_FX122  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_4_FY122  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_4_FY122  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_4_FZ122  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_force  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_4_FZ122  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_4_MX122  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_torque  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_4_MX122  &
   active = off  &
   color = WHITE
!
measure create object  &
   measure_name = .MODEL_1.Pivot_Inter_4_MY122  &
   from_first = yes  &
   object = .MODEL_1.Pivot_Inter_4  &
   coordinate_rframe = .MODEL_1.SOL1.cm  &
   characteristic = element_torque  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.Pivot_Inter_4_MY122  &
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
measure create point  &
   measure_name = .MODEL_1.cm_X2  &
   point = .MODEL_1.SOL_2.cm  &
   characteristic = translational_displacement  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_X2  &
   active = off  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_Y2  &
   point = .MODEL_1.SOL_2.cm  &
   characteristic = translational_displacement  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_Y2  &
   active = off  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_Z2  &
   point = .MODEL_1.SOL_2.cm  &
   characteristic = translational_displacement  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_Z2  &
   active = off  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_DX2  &
   point = .MODEL_1.SOL_2.cm  &
   characteristic = translational_velocity  &
   component = x_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_DX2  &
   active = off  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_DY2  &
   point = .MODEL_1.SOL_2.cm  &
   characteristic = translational_velocity  &
   component = y_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_DY2  &
   active = off  &
   color = WHITE
!
measure create point  &
   measure_name = .MODEL_1.cm_DZ2  &
   point = .MODEL_1.SOL_2.cm  &
   characteristic = translational_velocity  &
   component = z_component  &
   create_measure_display = no
!
data_element attributes  &
   data_element_name = .MODEL_1.cm_DZ2  &
   active = off  &
   color = WHITE
!
!---------------------------- Function definitions ----------------------------!
!
!
constraint modify general_constraint  &
   general_constraint_name = .MODEL_1.GCON_1  &
   function = "DM( .MODEL_1.SOL1.R_P123, .MODEL_1.ground.R20)-0.2"
!
constraint modify general_constraint  &
   general_constraint_name = .MODEL_1.GCON_2  &
   function = "DM( .MODEL_1.SOL_2.R_P220, .MODEL_1.SOL1.R_P143)-200"
!
!--------------------------- Expression definitions ---------------------------!
!
!
defaults coordinate_system  &
   default_coordinate_system = ground
!
material modify  &
   material_name = .MODEL_1.steel  &
   density = (7801.0(kg/meter**3))  &
   youngs_modulus = (2.07E+11(Newton/meter**2))
!
geometry modify shape block  &
   block_name = .MODEL_1.SOL_2.BOX_3  &
   diag_corner_coords =   &
      (200.0mm),  &
      (-200.0mm),  &
      (200.0mm)
!
geometry modify shape force  &
   force_name = .MODEL_1.BUSHING_1_force_graphic_1  &
   applied_at_marker_name = (.MODEL_1.BUSHING_Inter_1.i)
!
geometry modify shape force  &
   force_name = .MODEL_1.BUSHING_2_force_graphic_1  &
   applied_at_marker_name = (.MODEL_1.BUSHING_Inter_2.i)
!
model display  &
   model_name = MODEL_1
