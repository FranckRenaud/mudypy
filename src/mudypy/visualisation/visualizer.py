# -*- coding: utf-8 -*-
"""
Created on Fri Dec  5 21:19:11 2025

@author: renaudf
"""

import pyvista as pv
from .camera import CameraController
from .manager_mesh import MeshManager
from .manager_selection import SelectionManager
from .manager_ui import UIManager


class Geometry:
    def __init__(self):
        self.mesh = None
        self.bounds = None
        self.center = None

    def read_file(self, file):
        # Charge un maillage et retourne un pyvista.Dataset
        self.mesh = pv.read(file)

        # Extract other properties
        self._prop_from_dataset()

    def polyData(self, *args, **kwargs):
        # lines = pv.CellArray.from_regular_cells(lines)
        self.mesh = pv.PolyData(*args, **kwargs)

        # Extract other properties
        self._prop_from_dataset()

    def _prop_from_dataset(self):

        # Return the bounding box of this dataset.
        self.bounds = self.mesh.bounds

        # Return the center of the bounding box.
        self.center = self.mesh.center


class Visualizer:
    """Orchestrateur principal - délègue aux sous-systèmes."""

    def __init__(self, title="Visualiseur MuDyPy"):
        self.plotter = pv.Plotter(title=title)
        self.plotter.add_axes() # Repère en bas à gauche

        # Sous-systèmes
        self.cam_control = CameraController( self.plotter,
            start_timer_callback=self._start_camera_timer)
        self.mesh_man = MeshManager(self.plotter)
        self.selection = SelectionManager(self.plotter)
        self.ui = UIManager(self.plotter)

        # Animation
        self.is_playing = False
        self.time = 0.0
        self.timestep = 0.02
        self.timer_id = None

        # Raccourcis
        self._setup_key_events()
        self._timer_callback_added = False

    def _setup_key_events(self):
        """Configure les raccourcis clavier."""
        self.plotter.add_key_event("0", self.view_ortho)
        self.plotter.add_key_event("1", self.view_left)
        self.plotter.add_key_event("2", self.view_back)
        self.plotter.add_key_event("3", self.view_right)
        self.plotter.add_key_event("4", self.view_front)
        self.plotter.add_key_event("5", self.view_top)
        self.plotter.add_key_event("6", self.view_bottom)
        self.plotter.add_key_event("7", self.view_iso1)
        self.plotter.add_key_event("8", self.view_iso2)
        self.plotter.add_key_event("space", self.toggle_play)

    def view_ortho(self):
        """Gère les changements de vue."""
        is_ortho = self.cam_control.toggle_ortho()
        msg = "Vue orthographique" if is_ortho else "Vue perspective"
        self.ui.show_message(msg)

    def view_left(self):
        self.cam_control.view_left()
        self.ui.show_message("Left view")

    def view_right(self):
        self.cam_control.view_right()
        self.ui.show_message("Right view")

    def view_front(self):
        self.cam_control.view_front()
        self.ui.show_message("Front view")

    def view_back(self):
        self.cam_control.view_back()
        self.ui.show_message("Back view")

    def view_top(self):
        self.cam_control.view_top()
        self.ui.show_message("Top view")

    def view_bottom(self):
        self.cam_control.view_bottom()
        self.ui.show_message("Bottom view")

    def view_iso1(self):
        self.cam_control.view_iso1()
        self.ui.show_message("Iso view 1")

    def view_iso2(self):
        self.cam_control.view_iso2()
        self.ui.show_message("Iso view 2")

    def _center_on_selected(self):
        """Centre la caméra sur le maillage sélectionné."""
        if not self.selection.selected_actor:
            return

        mesh_info = self.mesh_man.get_mesh_info(self.selection.selected_actor)
        if mesh_info:
            mesh = mesh_info['mesh']
            center = mesh.center
            bounds = mesh.bounds

            # Déléguer au CameraController
            self.cam_control.center_on_bounds(center, bounds)
            self.ui.show_message(f"Centré sur {mesh_info['name']}")

    def add(self, obj, **kwargs):
        """Délègue au MeshManager."""
        self.mesh_man.add(obj, **kwargs)


    def on_right_click(self, obj, event):
        """Gère le clic droit."""
        click_pos = self.plotter.iren.interactor.GetEventPosition()
        actor = self.selection.pick_mesh(
            click_pos[0], click_pos[1], self.mesh_man.meshes)

        if actor:
            self.selection.select_actor(actor)
            mesh_info = self.mesh_man.get_mesh_info(actor)
            self.ui.update_selection_label(mesh_info['name'])
            self.ui.show_message(f"Sélectionné: {mesh_info['name']}")
        else:
            self.selection.deselect()
            self.ui.update_selection_label(None)

    def on_key_press(self, obj, event):
        """Gestionnaire centralisé des touches."""
        key = self.plotter.iren.interactor.GetKeySym().lower()

        # Actions sans sélection
        # ----------------------
        # Help
        if key == 'h':
            self.ui.toggle_help()

        # Focus
        elif key == 'f':
            if self.cam_control.restore_initial_view():
                self.ui.show_message("Vue initiale restaurée")
            else:
                self.ui.show_message("Aucune vue initiale")

        # Opacity
        elif key == 'o':
            self.mesh_man.reset_all_opacity()
            self.ui.show_message("Opacités réinitialisées")

        # Save View
        elif key in ('plus', 'kp_add'):
            self.cam_control.save_custom_view()
            self.ui.show_message("Vue sauvegardée")

        # Custom view
        elif key in ('9'):
            if self.cam_control.restore_custom_view():
                self.ui.show_message("Vue personnalisée restaurée")
            else:
                self.ui.show_message("Aucune vue personnalisée")

        # Actions avec sélection
        # ----------------------
        elif self.selection.selected_actor:

            if key == 'i':
                self._show_mesh_info()

            elif key == 't':
                mesh_info = self.mesh_man.get_mesh_info(
                    self.selection.selected_actor)
                opacity = self.selection.toggle_opacity(mesh_info)
                status = "OPAQUE" if opacity == 1.0 else "TRANSPARENT"
                self.ui.show_message(status)

            elif key == 'c':
                self._center_on_selected()

            elif key == 'x':
                self.selection.isolate_selected(
                    self.mesh_man.get_all_actors(), self.mesh_man.meshes)
                self.ui.show_message("Solide isolé")

            elif key == 's':
                self.selection.toggle_highlight()
                self.ui.show_message("Surbrillance basculée")

            elif key == 'escape':
                self.selection.deselect()
                self.ui.update_selection_label(None)
                self.ui.show_message("Désélection")

    def _show_mesh_info(self):
        """Affiche les informations du maillage sélectionné."""
        if not self.selection.selected_actor:
            return

        mesh_info = self.mesh_man.get_mesh_info(self.selection.selected_actor)
        if mesh_info:
            name = mesh_info['name']
            data = mesh_info['data']

            info_lines = [f"═══ {name} ═══"]

            if data:
                for key, value in data.items():
                    info_lines.append(f"{key}: {value}")

            mesh = mesh_info['mesh']
            info_lines.append(f"Points: {mesh.n_points}")
            info_lines.append(f"Cellules: {mesh.n_cells}")
            info_lines.append(f"Opacité: {mesh_info['opacity']:.2f}")

            message = "\n".join(info_lines)
            self.ui.show_info(message)
            print("\n" + message)

    def _start_camera_timer(self):
        """Démarre un timer pour la transition."""
        iren = self.plotter.iren.interactor
        iren.CreateOneShotTimer(self.cam_control.mvt_anim.frame_delay)
        iren.AddObserver("TimerEvent", self._timer_camera_tick)

    def _timer_camera_tick(self, obj, event):
        """Tick du timer de transition caméra."""
        if self.cam_control.update_transition():
            self._start_camera_timer()

    def toggle_play(self):
        """Bascule play/pause de l'animation."""
        self.is_playing = not self.is_playing
        if self.is_playing:
            self._start_animation_timer()
            self.ui.show_message("▶ Animation démarrée")
        else:
            self._stop_animation_timer()
            self.ui.show_message("⏸ Animation en pause")

    def _start_animation_timer(self):
        """Démarre le timer pour l'animation."""
        if self.timer_id is None:
            iren = self.plotter.ren_win.GetInteractor()
            self.timer_id = iren.CreateRepeatingTimer(int(self.timestep*1000))
            if not self._timer_callback_added:
                iren.AddObserver("TimerEvent", lambda obj,
                                 event: self._animation_tick())
                self._timer_callback_added = True
        self.is_playing = True

    def _stop_animation_timer(self):
        """Arrête le timer de l'animation."""
        if self.timer_id is not None:
            try:
                iren = self.plotter.ren_win.GetInteractor()
                iren.DestroyTimer(self.timer_id)
            except Exception:
                pass
            self.timer_id = None
        self.is_playing = False

    def _animation_tick(self):
        """Callback du timer - à surcharger pour animer les maillages."""
        self.time += self.timestep
        # L'utilisateur peut implémenter sa propre logique d'animation ici
        self.plotter.render()

    def show(self):
        """Affiche le viewer."""
        self.ui.setup()

        interactor = self.plotter.iren.interactor
        interactor.AddObserver('RightButtonPressEvent', self.on_right_click)
        interactor.AddObserver('KeyPressEvent', self.on_key_press)

        self.plotter.reset_camera()
        self.cam_control.save_initial_view()

        print("\n" + "="*40)
        print("VISUALISEUR INTERACTIF DE MAILLAGES 3D")
        print("="*40)
        print("\n⌨  RACCOURCIS - Sélection (après clic droit):")
        print("  • I   : Afficher les informations détaillées")
        print("  • T   : Basculer opaque/transparent")
        print("  • C   : Centrer la vue sur le maillage")
        print("  • X   : Isoler ce maillage (autres transparents)")
        print("  • S   : Basculer la surbrillance ON/OFF")
        print("  • ESC : Désélectionner")
        print("\n⌨  RACCOURCIS - Tout le temps (sans sélection):")
        print("  • F   : Restaurer focus/distance initiaux")
        print("  • O   : Réinitialiser toutes les opacités")
        print("\n⌨  RACCOURCIS - Vues:")
        print("  • 0   : Basculer projection orthographique/perspective")
        print("  • 1   : Vue gauche")
        print("  • 2   : Vue arrière")
        print("  • 3   : Vue droite")
        print("  • 4   : Vue avant")
        print("  • 5   : Vue de dessus")
        print("  • 6   : Vue de dessous")
        print("  • 7   : Vue isométrique 1")
        print("  • 8   : Vue isométrique 2")
        print("  • 9   : Restaurer la vue sauvegardée")
        print("  • +   : Sauvegarder la vue actuelle")
        print("\n⌨  ANIMATION:")
        print("  • SPACE : Play/Pause animation")
        print("\n💡 Le nom du maillage sélectionné s'affiche en haut à gauche")
        print("💡 Les informations s'affichent en bas à droite de la fenêtre")
        print("="*40 + "\n")

        self.plotter.show()
