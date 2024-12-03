Méthode de Newmark
==================

En entrée de \method{Newmark}() sont : 
\begin{itemize}
    \item t0, tf, dt : Temps initial, temps final et pas de temps.
    \item max\_step : maximum d'itération.
    \item rtol : tolérance relative.
    \item atol : tolérance absolue.
\end{itemize}
En sortie de \method{Newmark}() est donné l'état $\Etat$ à l'équilibre.\\


La philosophie du shéma de Newmark est d'estimer la contribution de l'accélération sur les variations de position et vitesse comme obtenu par moyenne pondéré entre l'accélération à $t=t_n$ et $t=t_{n+1}$ pour prédire position et vitesse à $t=t_{n+1}$.
\begin{equation}\label{eq: int num acc}
\System{ll}{
     \Etat_{n+1} &=  \Etat_{n} + dt\dEtat_{n} + \Frac{dt^2}{2}\int_{t_n}^{t_{n+1}}\ddEtat(t)dt \\[2ex]
    \dEtat_{n+1} &= \qquad\quad\,\dEtat_{n} + \;\, dt\int_{t_n}^{t_{n+1}}\ddEtat(t)dt
}\qquad\qquad\,
\end{equation}
Devient :
\begin{equation}\label{eq: Newmark schem}
\System{ll}{
     \Etat_{n+1} &=  \Etat_{n} + dt\dEtat_{n} + dt^2\left(\frac{1}{2} - \beta\right)\ddEtat_n + dt^2\beta\ddEtat_{n+1} \\[2ex]
    \dEtat_{n+1} &= \qquad\quad\,\dEtat_{n} + \;\, dt\left(1 - \gamma\right)\ddEtat_n + dt\gamma\ddEtat_{n+1}
}
\end{equation}

De plus, \eqref{eq: Newmark schem} met un lien de proportionnalité entre $\Etat_{n+1}$, $\dEtat_{n+1}$ et $\ddEtat_{n+1}$ que l'on exploite pour piloter les corrections de l'état et de ses dérivés par une variation d'état $\VarEtat$.
\begin{equation}
\agencer{ccc}{
    \diffd{\dEtat}{\Etat} = \gamma'\Eye & \text{et} & \diffd{\ddEtat}{\Etat} = \beta'\Eye
    \\[2ex]
    \gamma' = \Frac{\gamma}{dt\beta} & \text{et} & \beta' = \Frac{1}{dt^2\beta}
    }
\end{equation}
Les étapes pour la prédiction des états à $t=t_{n+1}$ par le schéma de Newmark sont :
\begin{itemize}
    \item Initialisation de $\Etat_{n+1}^*$, $\dEtat_{n+1}^*$, $\ddEtat_{n+1}^*$ et $\Lamb_{n+1}^*$ à partir des états à $t=t_n$.
    \item Itération de correction sur $\Etat_{n+1}^*$, $\dEtat_{n+1}^*$, $\ddEtat_{n+1}^*$ et $\Lamb_{n+1}^*$.
\end{itemize}
L'initialisation par d'un postula sur $\ddEtat_{n+1}^*$ et $\Lamb_{n+1}^*$ pour initialiser $\Etat_{n+1}^*$ et $\dEtat_{n+1}^*$. Ici nous, choisissons le postula de continuité des accélérations. L'initialisation est alors décrite par \eqref{eq: Newmark schem} et donner par :
\begin{equation}
\agencer{ccccc}{
    \X_{n+1}^* = \MatU_0\X_n
    & \text{avec} &
    \MatU_0 = \Matrice{rrrr}{
        \Eye  & dt\Eye & dt\Eye^2   & \ZerM \\
        \ZerM & \Eye   & dt\Eye\;\, & \ZerM \\
        \ZerM & \ZerM  & \Eye\;\,   & \ZerM \\
        \ZerM & \ZerM  & \ZerM\;\,  & \Eye  \\
    }
    & \text{et} &
    \X = \Vecteur{\Etat \\ \dEtat \\ \ddEtat \\ \Lamb}
}
\end{equation}

On pose $\ResiEtat$ et $\ResiLamb$ les résidus de \eqref{eq: eq evo} et $\Resi = \Vecteur{\ResiEtat \\ \ResiLamb}$.\\[1ex]
Pour la phase de correction, des itérations de corrections sont appliquées à $\X$ données par :
\begin{equation}
    \X^{k+1}_{n+1} = \X^{k}_{n+1} - \MatU_1\left(\JacDyn^{k}_{n+1}\right)^{-1}\Resi^{k}_{n+1}
\end{equation}
On pose :
\[
\agencer{ccc}
{
\JacDyn^{k}_{n+1} = \diffr{ \Resi }{ \X }\left( \X^{k}_{n+1} \right)
& \text{et} & 
\MatU_1 = \Matrice{rc}{
 \Eye        & \ZerM \\
 \gamma'\Eye & \ZerM \\
 \beta'\Eye  & \ZerM \\
 \ZerM       & \Eye  \\
}
}
\]
Ces itérations s'arrêtent si $\left|\Resi\right| < \text{atol}$ ou si le nombre de correction atteint max\_step.
\begin{figure}[h!]
    \centering
    \includegraphics[width=0.6\linewidth]{Figures/Newmark.png}
    \caption{Chaîne de call de \method{Newmark}()}
    \label{fig: call Newmark}
\end{figure}

\method{Newmark}() appel \method{\_Newmark}() pour construire $\JacDyn$ et $\Resi$ et \method{Newmark}() de \class{Interaction} qui pour chaque intéraction, ajoute des éléments à $\EffortGen$, $\Contr$, $\JacContr$ et $\JacDyn$.
Les entrées de \method{\_Newmark}() de \class{Model} sont :
\begin{itemize}
    \item t : Le temps.
    \item y : Contient $\Etat$ et $\dEtat$.
    \item ddy : Contient $\ddEtat$.
    \item $\lambda$ : Les multiplicateurs de Lagrange
\end{itemize}
En sortie de \method{\_Newmark}() de \class{Model} $\Resi$, $\JacDyn$.\\
Les entrées de \method{Newmark}() de \class{Interaction} sont :
\begin{itemize}
    \item t : Le temps.
    \item y : Contient $\Etat$ et $\dEtat$.
    \item $\lambda$ : Les multiplicateurs de Lagrange
    \item \_matrices : la propriété de \class{Model} qui contient les vecteurs et matrices pour la résolution numérique.
\end{itemize}
En sortie de \method{Newmark}() de \class{Interaction} \_matrices.\\
$\JacDyn$ est construit à partir de plusieurs matrices.
\begin{equation}
    \JacDyn = \Matrice{cc}{
    \beta'\MatMasseGen - \diffr{\EffortGen}{\Etat} - \gamma'\diffr{\EffortGen}{\dEtat} + \diffr{\JacContr^t}{\Etat}\Lamb + \diffr{\MatMasseGen}{\Etat}\ddEtat & \JacContr^t \\[2ex]
    \JacContr & 0
    }
\end{equation}
