# -*- coding: utf-8 -*-
"""
Created on Fri Dec  5 21:19:56 2025

@author: renaudf
"""

import numpy as np


def vectoriel(X):
    """Compute the matrix of vectoriel product."""
    X_tilde = np.array([
        [0, -X[2],  X[1]],
        [X[2],     0, -X[0]],
        [-X[1],  X[0],    0]])
    return X_tilde


def rotRodrigues(axe, phi):
    """Compute the Rodrigues rotation matrix."""
    R_paral = np.outer(axe, axe)
    perp = np.eye(3) - R_paral
    R_perp1 = perp * np.cos(phi)
    R_perp2 = vectoriel(axe) @ perp * np.sin(phi)
    R = R_paral + R_perp1 + R_perp2
    return R


def rotVersAxeTheta(R):
    """
    Identify a rotation axis and an angle.

    Utilise un quaternion identifié à partir d'une matrice de rotation
    puis calcul l'axe et l'angle de rotation.
    """
    M = np.array([
        [1,  1,  1],
        [1, -1, -1],
        [-1,  1, -1],
        [-1, -1,  1]])
    q = M @ np.diag(R) + np.ones(4)
    # Pour le cas où un arrondi numérique conduit à ()^2 = -1e-16
    # sinon le quaternion devient complexe
    q[q < 0] = 0
    q = np.sqrt(q / 4)
    if q[0] != 0:
        q[1] *= np.sign(R[2, 1] - R[1, 2])
        q[2] *= np.sign(R[0, 2] - R[2, 0])
        q[3] *= np.sign(R[1, 0] - R[0, 1])
    elif q[1] != 0:
        q[0] *= np.sign(R[2, 1] - R[1, 2])
        q[2] *= np.sign(R[1, 0] + R[0, 1])
        q[3] *= np.sign(R[0, 2] + R[2, 0])
    elif q[2] != 0:
        q[0] *= np.sign(R[0, 2] - R[2, 0])
        q[1] *= np.sign(R[1, 0] + R[0, 1])
        q[3] *= np.sign(R[2, 1] + R[1, 2])
    elif q[3] != 0:
        q[0] *= np.sign(R[1, 0] - R[0, 1])
        q[1] *= np.sign(R[0, 2] + R[2, 0])
        q[2] *= np.sign(R[2, 1] + R[1, 2])

    vecteur = q[1:]
    norme = np.linalg.norm(vecteur)
    if norme != 0:
        axe = vecteur / np.linalg.norm(vecteur)
    else:
        axe = np.array([1, 0, 0])

    s = vecteur @ axe
    c = q[0]
    phi = 2 * np.atan2(s, c)
    return axe, phi


class Camera:
    """
    Gère les propriétés d'une caméra.

    f = focal point (pv.camera.focal_point)
    p = camera position (pv.camera.position)
    d = distance of the focal point from the camera (pv.camera.distance)
    dir = Vector from the camera position to the focal point (pv.camera.direction)
    up = the “up” of the camera (pv.camera.up)
    """

    def __init__(self):
        self.f = None
        self.p = None
        self.d = None
        self.dir = None
        self.up = None
        self.R = None
        self.ready = False

    def read_cam(self, camera):
        """Lis les paramètres d'une caméra."""
        self.f = np.array(camera.focal_point)
        self.p = np.array(camera.position)
        self.d = camera.distance
        self.dir = np.array(camera.direction)
        self.up = np.array(camera.up)
        self.basis()
        self.ready = True

    def set_cam(self, f, p, up):
        """Renseigne les paramètres d'une caméra."""
        self.f = f
        self.p = p
        direction = f - p
        self.d = np.linalg.norm(direction)
        self.dir = direction / self.d
        self.up = up / np.linalg.norm(up)
        self.basis()
        self.ready = True

    def basis(self):
        """Calcule la base orthonormée (X=dir, Y=up, Z)."""
        x = self.dir / np.linalg.norm(self.dir)
        y = self.up - x * (x @ self.up)
        y = y / np.linalg.norm(y)
        z = np.cross(x, y)
        self.R = np.column_stack([x, y, z])


class AnimationCamera:
    """État de l'animation de caméra."""

    def __init__(self, duration=1.0, fps=60):
        self.duration = duration
        self.fps = fps
        self.steps = int(duration * fps)
        self.frame_delay = int(1000 / fps)
        # Etat de l'animation
        self.active = False
        self.step = 0
        # Paramètres d'animation
        self.axis = None
        self.angle = None


class CameraController:
    """
    Gère la caméra et ses animations.

    f = focal point (pv.camera.focal_point)
    p = camera position (pv.camera.position)
    d = distance of the focal point from the camera (pv.camera.distance)
    dir = Vector from the camera position to the focal point (pv.camera.direction)
    up = the “up” of the camera (pv.camera.up)
    """

    def __init__(self, plotter, start_timer_callback=None):
        self.plotter = plotter
        self.start_timer_callback = start_timer_callback  # Callback vers le viewer

        # Vues sauvegardées
        # Initial
        self.initial = Camera()

        # Custom
        self.custom = Camera()

        # Transition animation from 0 to 1
        self.mvt_0 = Camera()    # Start = 0
        self.mvt_1 = Camera()    # End = 1
        # Animation de transition
        self.mvt_anim = AnimationCamera(duration=1)

        # Projection
        self.is_ortho = False

    def save_initial_view(self):
        """Sauvegarde la vue initiale."""
        self.initial.read_cam(self.plotter.camera)

    def save_custom_view(self):
        """Sauvegarde une vue personnalisée."""
        self.custom.read_cam(self.plotter.camera)

    def restore_initial_view(self):
        """Restaure le focus et distance initiaux (garde l'angle)."""
        if self.initial.ready:
            self.animate_to(self.initial)
            return True
        return False

    def restore_custom_view(self):
        """Restaure la vue personnalisée."""
        if self.custom.ready:
            self.animate_to(self.custom)
            return True
        return False

    def toggle_ortho(self):
        """Bascule entre ortho et perspective."""
        if self.is_ortho:
            self.plotter.camera.ParallelProjectionOff()
            self.is_ortho = False
        else:
            self.plotter.camera.ParallelProjectionOn()
            self.is_ortho = True
        self.plotter.render()
        return self.is_ortho

    def view_left(self):
        # On récupère la position actuelle de la caméra
        curent = Camera()
        curent.read_cam(self.plotter.camera)
        # on garde le point focal, la distance et le up
        f = curent.f
        d = curent.d
        up = np.array([0., 0., 1.])
        # On change la position
        p = f + np.array([0., -d, 0.])
        new = Camera()
        new.set_cam(f, p, up)
        self.animate_to(new)

    def view_right(self):
        # On récupère la position actuelle de la caméra
        curent = Camera()
        curent.read_cam(self.plotter.camera)
        # on garde le point focal, la distance et le up
        f = curent.f
        d = curent.d
        up = np.array([0., 0., 1.])
        # On change la position
        p = f + np.array([0., d, 0.])
        new = Camera()
        new.set_cam(f, p, up)
        self.animate_to(new)

    def view_front(self):
        # On récupère la position actuelle de la caméra
        curent = Camera()
        curent.read_cam(self.plotter.camera)
        # on garde le point focal, la distance et le up
        f = curent.f
        d = curent.d
        up = np.array([0., 0., 1.])
        # On change la position
        p = f + np.array([-d, 0., 0.])
        new = Camera()
        new.set_cam(f, p, up)
        self.animate_to(new)

    def view_back(self):
        # On récupère la position actuelle de la caméra
        curent = Camera()
        curent.read_cam(self.plotter.camera)
        # on garde le point focal, la distance et le up
        f = curent.f
        d = curent.d
        up = np.array([0., 0., 1.])
        # On change la position
        p = f + np.array([d, 0., 0.])
        new = Camera()
        new.set_cam(f, p, up)
        self.animate_to(new)

    def view_top(self):
        # On récupère la position actuelle de la caméra
        curent = Camera()
        curent.read_cam(self.plotter.camera)
        # on garde le point focal, la distance et le up
        f = curent.f
        d = curent.d
        up = np.array([-1., 0., 0.])
        # On change la position
        p = f + np.array([0., 0., d])
        new = Camera()
        new.set_cam(f, p, up)
        self.animate_to(new)

    def view_bottom(self):
        # On récupère la position actuelle de la caméra
        curent = Camera()
        curent.read_cam(self.plotter.camera)
        # on garde le point focal, la distance et le up
        f = curent.f
        d = curent.d
        up = np.array([-1., 0., 0.])
        # On change la position
        p = f + np.array([0., 0., -d])
        new = Camera()
        new.set_cam(f, p, up)
        self.animate_to(new)

    def view_iso1(self):
        # On récupère la position actuelle de la caméra
        curent = Camera()
        curent.read_cam(self.plotter.camera)
        # on garde le point focal, la distance et le up
        f = curent.f
        d = curent.d
        up = np.array([0., 0., 1.])
        # On change la position
        p = f + 0.577 * d * np.array([-1., -1., +1.])
        new = Camera()
        new.set_cam(f, p, up)
        self.animate_to(new)

    def view_iso2(self):
        # On récupère la position actuelle de la caméra
        curent = Camera()
        curent.read_cam(self.plotter.camera)
        # on garde le point focal, la distance et le up
        f = curent.f
        d = curent.d
        up = np.array([0., 0., 1.])
        # On change la position
        p = f + 0.577 * d * np.array([+1., +1., +1.])
        new = Camera()
        new.set_cam(f, p, up)
        self.animate_to(new)

    def center_on_bounds(self, center, bounds):
        """Centre la caméra sur un objet défini par son centre et ses bounds."""
        # Calculer la taille de l'objet
        size = max(bounds[1] - bounds[0], bounds[3] - bounds[2], bounds[5] - bounds[4])
        distance = size * 2.5

        # Position actuelle de la caméra pour garder la direction
        current = Camera()
        current.read_cam(self.plotter.camera)

        # Nouvelle position : même direction mais centrée sur l'objet
        direction = current.dir
        new_position = center - direction * distance

        # Créer la nouvelle caméra
        new_cam = Camera()
        new_cam.set_cam(center, new_position, current.up)

        # Animer vers cette position
        self.animate_to(new_cam)

    def animate_to(self, cam):
        """Anime la caméra vers une position cible."""
        # Votre logique actuelle d'animation
        self.mvt_anim.active = True
        self.mvt_anim.step = 0

        # Caméra initiale
        self.mvt_0.read_cam(self.plotter.camera)
        # Caméra finale
        self.mvt_1 = cam

        """
        On cherche l'axe u et l'angle theta de rotation
        pour définir la matrice de Rodrigues telle que
        [x2, y2, z2] = [R(u, theta)] @ [x1, y1, z1]
        """
        # Matrice de rotation
        xyz0 = self.mvt_0.R
        xyz1 = self.mvt_1.R
        R = xyz1 @ xyz0.T
        # Extraction de l'axe et de l'angle via les quaternions
        axe, phi = rotVersAxeTheta(R)
        self.mvt_anim.axe = axe
        self.mvt_anim.phi = phi

        # Démarrer le timer via le callback (délégation au viewer)
        if self.start_timer_callback:
            self.start_timer_callback()

    def update_transition(self):
        """Mise à jour de l'animation (appelée par le timer)."""
        if not self.mvt_anim.active:
            return False

        self.mvt_anim.step += 1
        t = self.mvt_anim.step / self.mvt_anim.steps
        t = t * t * (3 - 2 * t)  # smoothstep

        # Caméras de départ et d'arrivée
        cam0 = self.mvt_0
        cam1 = self.mvt_1

        # Focale
        new_focal = cam0.f + t * (cam1.f - cam0.f)

        # Distance
        d = cam0.d + t * (cam1.d - cam0.d)

        # Rotation Rodrigues
        theta = self.mvt_anim.phi * t
        R = rotRodrigues(self.mvt_anim.axe, theta)
        base = R @ cam0.R

        # Position
        new_pos = new_focal - d * base[:, 0]

        # View up
        new_up = base[:, 1]

        # Appliquer
        self.plotter.camera.position = new_pos
        self.plotter.camera.focal_point = new_focal
        self.plotter.camera.view_up = new_up
        self.plotter.render()

        if self.mvt_anim.step >= self.mvt_anim.steps:
            # Animation terminée --> False
            self.mvt_anim.active = False
            return False
        else:
            # Continuer l'animation --> True
            return True
