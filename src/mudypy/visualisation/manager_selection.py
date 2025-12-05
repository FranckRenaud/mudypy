# -*- coding: utf-8 -*-
"""
Created on Fri Dec  5 21:24:57 2025

@author: renaudf
"""

from vtkmodules.vtkRenderingCore import vtkCellPicker


class SelectionManager:
    """Gère la sélection et les effets visuels."""

    def __init__(self, plotter):
        self.plotter = plotter
        self.selected_actor = None

        # Picker
        self.picker = vtkCellPicker()
        self.picker.SetTolerance(0.0005)

    def pick_mesh(self, x, y, meshes):
        """Sélectionne un maillage au point (x,y)."""
        self.picker.Pick(x, y, 0, self.plotter.renderer)
        picked_actor = self.picker.GetActor()

        if picked_actor and picked_actor in meshes:
            return picked_actor

        return None

    def select_actor(self, actor):
        """Sélectionne un acteur."""
        if self.selected_actor:
            self.unhighlight(self.selected_actor)
        self.selected_actor = actor
        if actor:
            self.highlight(actor)

    def deselect(self):
        """Désélectionne tout."""
        if self.selected_actor:
            self.unhighlight(self.selected_actor)
            self.selected_actor = None

    def highlight(self, actor):
        """Ajoute la surbrillance."""
        actor.GetProperty().SetEdgeVisibility(True)
        actor.GetProperty().SetEdgeColor(1.0, 1.0, 0.0)
        actor.GetProperty().SetLineWidth(2.0)
        actor.GetProperty().SetRenderLinesAsTubes(True)

    def unhighlight(self, actor):
        """Retire la surbrillance."""
        actor.GetProperty().SetEdgeVisibility(False)
        actor.GetProperty().SetLineWidth(1.0)

    def toggle_highlight(self):
        """Bascule la surbrillance."""
        if self.selected_actor:
            is_highlighted = self.selected_actor.GetProperty().GetEdgeVisibility()
            if is_highlighted:
                self.unhighlight(self.selected_actor)
            else:
                self.highlight(self.selected_actor)

    def toggle_opacity(self, mesh_info):
        """Bascule l'opacité du maillage sélectionné."""
        if not self.selected_actor:
            return None

        current_opacity = mesh_info['opacity']
        new_opacity = 0.3 if current_opacity == 1.0 else 1.0

        self.selected_actor.GetProperty().SetOpacity(new_opacity)
        mesh_info['opacity'] = new_opacity

        return new_opacity

    def isolate_selected(self, all_actors, meshes):
        """Isole le maillage sélectionné."""
        if not self.selected_actor:
            return False

        for actor in all_actors:
            if actor != self.selected_actor:
                actor.GetProperty().SetOpacity(0.1)
                meshes[actor]['opacity'] = 0.1
            else:
                actor.GetProperty().SetOpacity(1.0)
                meshes[actor]['opacity'] = 1.0

        return True
