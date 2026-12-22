# melonDS HD (Dragon Quest IX)

Version de melonDS avec des améliorations de rendu, sans modification du jeu :

- **Tessellation automatique** : les surfaces courbes (personnages, monstres, équipements, décors) sont subdivisées et arrondies à l'affichage.
- **Ombrage doux** : un éclairage léger donne du volume aux modèles.
- **Textures lissées** (rendu OpenGL) : fini les gros pixels.

Le jeu tourne exactement comme sur la console d'origine : seule l'image envoyée à la carte graphique est enrichie.

## Utilisation
1. Télécharger `melonDS.exe` depuis l'onglet **Actions** (dernière compilation réussie, rubrique *Artifacts*).
2. Dans melonDS : *Config → Video settings → OpenGL (Classic)*, et une échelle interne de 4x ou plus.
3. Les réglages sont dans `melonDS-HD.ini`, créé au premier lancement à côté de la configuration de melonDS.

Basé sur melonDS (GPLv3), https://github.com/melonDS-emu/melonDS
