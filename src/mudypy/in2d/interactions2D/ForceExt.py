import numpy as np
from ...interaction import Interaction


class ForceExterieure(Interaction):
    """
    Force extérieure tabulée appliquée en un point d'un solide.

    n_c = 0 : aucune contrainte cinématique.
    Contribue uniquement au vecteur B (second membre dynamique).

    Si la force est appliquée en un point A ≠ G, un moment est
    automatiquement calculé via la puissance virtuelle :
        moment = Fz * GA_x - Fx * GA_z
    avec GA exprimé dans R0 (dépend de theta).

    Paramètres
    ----------
    tag_S  : str
        Tag du solide sur lequel la force est appliquée.
    tag_F  : str
        Tag du repère du point d'application (ex. "G", "EG", "ED").
        Si "G" : pas de moment (GA = 0).
    t_tab  : array-like
        Vecteur des instants de la table [s].
    Fx_tab : array-like
        Composante horizontale de la force [N], même taille que t_tab.
    Fz_tab : array-like
        Composante verticale de la force [N], même taille que t_tab.
    """

    def __init__(self, tag_S="tag_S", tag_F="G",
                 t_tab=np.array([0., 1.]),
                 Fx_tab=np.array([0., 0.]),
                 Fz_tab=np.array([0., 0.])):
        super().__init__()
        # Aucune contrainte cinématique
        self.n_c = 0
        self.ind_c = []
        # Paramètres utilisateur
        self.tag_S = tag_S
        self.tag_F = tag_F
        self.t_tab = np.asarray(t_tab,  dtype=float)
        self.Fx_tab = np.asarray(Fx_tab, dtype=float)
        self.Fz_tab = np.asarray(Fz_tab, dtype=float)
        # Remplis par _build()
        self.GP_Rs = np.zeros(2)
        self.ind_q = []
        self.ind_dq = []

    def _build(self, solids, param, info):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        # vecteur GA dans le repère du solide (constant)
        self.GP_Rs = f.position
        # indices [x, z, theta] dans le vecteur global
        self.ind_q = s.ind_q
        self.ind_dq = s.ind_dq

    def fun(self, t, y, matrices):
        """Ajoute la force tabulée au vecteur B à l'instant t."""
        # Interpolation linéaire 
        Fx = float(np.interp(t, self.t_tab, self.Fx_tab))
        Fz = float(np.interp(t, self.t_tab, self.Fz_tab))

        # Angle du solide à l'instant t
        theta = float(y[self.ind_q[2]])

        # Vecteur GA exprimé dans R0 (rotation de theta)
        gx, gz = self.GP_Rs[0], self.GP_Rs[1]
        GA_x = np.cos(theta) * gx - np.sin(theta) * gz
        GA_z = np.sin(theta) * gx + np.cos(theta) * gz

        # Contribution au second membre B (puissance virtuelle)
        matrices.B[self.ind_q[0]] += Fx
        matrices.B[self.ind_q[1]] += Fz
        matrices.B[self.ind_q[2]] += Fz * GA_x - Fx * GA_z   # moment si A ≠ G

        return matrices

 # ── Méthodes requises par l'interface Interaction ─────────────────────────
    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        return matrices

    def draw(self):
        pass

    def static(self, y, lamb, matrices):
        return matrices

    def newmark(self, t, y, lamb, matrices):
        return matrices

    def copy(self):
        c = ForceExterieure(
            tag_S=self.tag_S,
            tag_F=self.tag_F,
            t_tab=self.t_tab.copy(),
            Fx_tab=self.Fx_tab.copy(),
            Fz_tab=self.Fz_tab.copy(),
        )
        c.GP_Rs = self.GP_Rs.copy()
        c.ind_q = self.ind_q
        c.ind_dq = self.ind_dq
        return c

    def __repr__(self):
        s = super().__repr__()
        s += f".tag_S  = {self.tag_S}\n"
        s += f".tag_F  = {self.tag_F}\n"
        s += f".GP_Rs  = {self.GP_Rs}\n"
        s += f".t_tab  : {len(self.t_tab)} points, "
        s += f"[{self.t_tab[0]:.3f} … {self.t_tab[-1]:.3f}] s\n"
        s += f".Fx_tab : min={self.Fx_tab.min()                              :+.2f} N, max={self.Fx_tab.max():+.2f} N\n"
        s += f".Fz_tab : min={self.Fz_tab.min()                              :+.2f} N, max={self.Fz_tab.max():+.2f} N\n"
        return s
