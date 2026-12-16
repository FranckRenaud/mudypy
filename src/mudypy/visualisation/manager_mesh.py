# -*- coding: utf-8 -*-
"""
Created on Fri Dec  5 21:31:11 2025

@author: renaudf
"""

import pyvista as pv


class MeshManager:
    """Gère l'ajout, la suppression et les propriétés des maillages."""

    def __init__(self, plotter):
        self.plotter = plotter
        self.meshes = {}  # {actor: {mesh, name, data, opacity, color}}
        self.updaters = {}

    # def add_mesh(self, mesh, name, data_info=None, opacity=1.0, color='white', **kwargs):
    #     """Ajoute un maillage."""
    #     actor = self.plotter.add_mesh(
    #         mesh, name=name, opacity=opacity, color=color, pickable=True, **kwargs)
    #     self.meshes[actor] = {
    #         'mesh': mesh,
    #         'name': name,
    #         'data': data_info or {},
    #         'opacity': opacity,
    #         'original_color': color
    #     }
    #     return actor

    def add(self, obj, **kwargs):

        # Visual property of the object to be added to the plotter
        visuals = obj.visual_get()

        for visu in visuals:
            # Création d'un objet pyvista.PolyData = ppd
            ppd = pv.PolyData(visu.mesh.points, verts=visu.mesh.verts,
                              lines=visu.mesh.lines, faces=visu.mesh.faces)

            # For frame objects ==> RGB colors
            if visu.kind == "frame":
                ppd.cell_data['rgb'] = visu.cell_data['rgb']
                actor = self.plotter.add_mesh(ppd, scalars='rgb', rgb=True),
                # render_points_as_spheres=visu.param.render_points_as_spheres,
                # point_size=visu.param.point_size)
            # For Solids objects ==> mono color
            else:
                actor = self.plotter.add_mesh(ppd),
            self.meshes[id(visu)] = actor

        self.update()

    def add_PolyData(self, obj, **kwargs):
        actor = self.plotter.add_mesh(obj, **kwargs)
        return actor

    def update(self):
        pass

    def get_mesh_info(self, actor):
        """Retourne les infos d'un maillage."""
        return self.meshes.get(actor)

    def get_all_actors(self):
        """Retourne tous les acteurs."""
        return list(self.meshes.keys())

    def reset_all_opacity(self):
        """Réinitialise toutes les opacités."""
        for actor in self.meshes:
            actor.GetProperty().SetOpacity(1.0)
            self.meshes[actor]['opacity'] = 1.0
