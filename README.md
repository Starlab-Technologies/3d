# 3D modely

Modely pro 3D tisk od Starlab Technologies. Každý model má vlastní složku.

| Složka | Model | Soubory |
|---|---|---|
| [`koleno`](koleno) | Koleno 90° ze dvou polovin pro ventilátor Vents TT 100 T na pozinkovou trubku 135–137 mm, stahované šrouby M4 | STL obou polovin, generátor v Pythonu. Dolní polovinu tiskněte z `koleno_puleny_dolni_matice_OPRAVA_v4.stl` (upravená drážka u ventilátoru, generátor ji zatím neumí). |
| [`spunt`](spunt) | Špunt 20 mm s dírou 9 mm pro samořezný šroub | STL |

## Tisk

Modely tiskneme na Prusa MK3S z PETG, tryska 0,4 mm. Koleno má vrstvu 0,3 mm a podpěry.
G-code v repozitáři není, STL si naslicujte pro svou tiskárnu.

## Úprava kolena

Rozměry jsou nahoře v `koleno/koleno_puleny_generator.py`. STL se uloží do aktuální složky:

```sh
pip install manifold3d trimesh numpy
cd koleno && python3 koleno_puleny_generator.py
```
