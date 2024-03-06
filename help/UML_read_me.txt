# Dans le anaconda power prompt

# installation de pyreverse dans le'environnement camera
conda activate camera
conda install pylint
conda install graphviz

# Options de pyreverse
pyreverse -h

# Uitilisation de pyreverse
pyreverse "C:\Users\renaudf\OneDrive - Supmeca\09 - Multicorps\0 - Code Multicorps\multicorps" -d "C:\Users\renaudf\OneDrive - Supmeca\09 - Multicorps\0 - Code Multicorps\aide" -f 'ALL' -my -o png --colorized -p 0_tout

pyreverse "C:\Users\renaudf\OneDrive - Supmeca\09 - Multicorps\0 - Code Multicorps\multicorps" -d "C:\Users\renaudf\OneDrive - Supmeca\09 - Multicorps\0 - Code Multicorps\aide" -f 'ALL' -my -o png --colorized -c multicorps.multibody2D._interaction2D.SpringDashpot -p 1_ressort