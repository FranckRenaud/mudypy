# -*- coding: utf-8 -*-
"""
Created on Fri Dec  5 21:27:00 2025

@author: renaudf
"""

from vtkmodules.vtkRenderingCore import vtkTextActor
from vtkmodules.vtkRenderingAnnotation import vtkCornerAnnotation


class UIManager:
    """Gère l'interface utilisateur (labels, panneaux)."""

    def __init__(self, plotter):
        self.plotter = plotter
        self.selection_label = None
        self.shortcuts_label = None
        self.info_panel = None
        self.message_panel = None
        self.help_visible = True

    def setup(self):
        """Initialise tous les éléments UI."""
        self.create_selection_label()
        self.create_shortcuts_panel()
        self.create_message_panel()
        self.create_info_panel()

    def create_selection_label(self):
        """Label du maillage sélectionné (en bas à gauche)."""
        self.selection_label = vtkTextActor()
        self.selection_label.SetInput("")
        self.selection_label.GetTextProperty().SetFontSize(20)
        self.selection_label.GetTextProperty().SetColor(0.0, 0.7, 0.0)
        self.selection_label.GetTextProperty().SetBold(True)
        self.selection_label.GetTextProperty().SetShadow(True)
        self.selection_label.SetPosition(10, 10)
        self.plotter.renderer.AddActor2D(self.selection_label)

    def create_shortcuts_panel(self):
        """Panneau des raccourcis (en haut à gauche)."""
        self.shortcuts_label = vtkCornerAnnotation()
        self.shortcuts_label.SetLinearFontScaleFactor(2)
        self.shortcuts_label.SetNonlinearFontScaleFactor(1)
        self.shortcuts_label.SetMaximumFontSize(16)
        self.shortcuts_label.SetText(2, "help : hit \"h\" button")
        self.shortcuts_label.GetTextProperty().SetColor(0., 0., 0.)
        self.shortcuts_label.GetTextProperty().SetBold(False)
        self.plotter.renderer.AddViewProp(self.shortcuts_label)

    def create_info_panel(self):
        """Panneau d'informations (en bas à droite)."""
        self.info_panel = vtkCornerAnnotation()
        self.info_panel.SetLinearFontScaleFactor(2)
        self.info_panel.SetNonlinearFontScaleFactor(1)
        self.info_panel.SetMaximumFontSize(14)
        self.info_panel.SetText(1, "")
        self.info_panel.GetTextProperty().SetColor(0, 0, 0.8)
        self.info_panel.GetTextProperty().SetBold(False)
        self.plotter.renderer.AddViewProp(self.info_panel)


    def create_message_panel(self):
        """Panneau de message (en haut à droite)."""
        self.message_panel = vtkCornerAnnotation()
        self.message_panel.SetLinearFontScaleFactor(2)
        self.message_panel.SetNonlinearFontScaleFactor(1)
        self.message_panel.SetMaximumFontSize(14)
        self.message_panel.SetText(3, "")
        self.message_panel.GetTextProperty().SetColor(0.6, 0.6, 0)
        self.message_panel.GetTextProperty().SetBold(False)
        self.plotter.renderer.AddViewProp(self.message_panel)

    def update_selection_label(self, actor_name):
        """Met à jour le label de sélection."""
        if actor_name:
            self.selection_label.SetInput(actor_name)
        else:
            self.selection_label.SetInput("")
        self.plotter.render()

    def show_message(self, message):
        """Affiche un message temporaire."""
        self.message_panel.SetText(3, message)
        # self.message_panel.GetTextProperty().SetColor(0.6, 0.6, 0)
        self.plotter.render()

    def show_info(self, message):
        """Affiche des informations détaillées en bas à gauche (en bleu)."""
        self.info_panel.SetText(1, message)  # Position 1 = bas à gauche
        # self.info_panel.GetTextProperty().SetColor(0, 0, 0.8)  # Bleu
        self.plotter.render()

    def toggle_help(self):
        """Affiche/masque l'aide."""
        self.help_visible = not self.help_visible
        if self.help_visible:
            shortcuts_text = (
                "═══ RACCOURCIS ═══\n"
                "h : help | f : Focus init. | o : Opacités init.\n"
                "\n"
                "Vues :\n"
                "  0 : Ortho | 1 : Gauche | 2 : Arrière | 3 : Droite\n"
                "  4 : Avant | 5 : Haut | 6 : Bas | 7/8 : Iso\n"
                "  + : Sauvegarder vue | 9 : Rappeler vue\n"
                "\n"
                "Animation : espace\n"
                "\n"
                "Sélection (après un clic droit) :\n"
                "  i : Infos | t : Transparence | c : Centrer\n"
                "  x : eXergue | s : Surbrillance | esc : Désél.\n"
            )
            self.shortcuts_label.SetText(2, shortcuts_text)
        else:
            self.shortcuts_label.SetText(2, "help : hit \"h\" button")
        self.plotter.render()
