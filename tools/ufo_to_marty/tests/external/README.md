# Tests sur des UFO publics réels

Cette suite est volontairement **opt-in** : elle télécharge et exécute du code
Python provenant de modèles UFO externes. Elle ne fait donc pas partie des tests
hors-ligne lancés par défaut.

## Modèles retenus

| ID | Modèle | Rôle du test | Résultat attendu |
|---|---|---|---|
| `scalar_toy` | UFO scalaire dynamique de `ufo_model_loader` | Référence externe minimale sans ghosts | validation stricte et conversion complètes |
| `dark_photon` | `DarkPhoton_UFO` du tutoriel MG5 | Imports UFO anciens, SM complet, dark photon, ghosts et Goldstones | rejet strict explicite des ghosts, puis conversion permissive en sautant les objets non pris en charge |
| `heavy_n_majorana` | `Seesaw_TypeI_UFO` officiel HeavyN | Majorana, trois HNL, interactions avec W/Z/H | chargement et contrôles physiques ; conversion permissive en conservant le sous-ensemble physique pris en charge |
| `anomaly_free_zprime` | UFO NLO officiel du Z' sans anomalie | vecteur Z', fermion de matière noire, couleur et collections NLO | chargement et contrôles de structure ; conversion permissive du sous-ensemble pris en charge |

Un résultat « diagnostic attendu » n'est pas assimilé à un succès de
conversion. Il vérifie que l'importeur identifie précisément une fonctionnalité
non prise en charge au lieu de planter ou de supprimer silencieusement des
objets.

## Lancer les tests

Depuis la racine du dépôt MARTY :

```bash
PYTHONPATH=tools/ufo_to_marty \
python3 tools/ufo_to_marty/tests/external/run_real_ufo_tests.py
```

Un seul modèle :

```bash
PYTHONPATH=tools/ufo_to_marty \
python3 tools/ufo_to_marty/tests/external/run_real_ufo_tests.py \
  --model scalar_toy
```

Relancer les téléchargements :

```bash
PYTHONPATH=tools/ufo_to_marty \
python3 tools/ufo_to_marty/tests/external/run_real_ufo_tests.py \
  --all --refresh
```

Le rapport détaillé est écrit par défaut dans :

```text
build/ufo-real-models/report.json
```

## Afficher des règles représentatives

Le runner peut imprimer directement les vertex UFO avec leur base de couleur,
leur structure de Lorentz et la valeur symbolique des couplages :

```bash
PYTHONPATH=tools/ufo_to_marty \
python3 tools/ufo_to_marty/tests/external/run_real_ufo_tests.py \
  --model dark_photon \
  --dump-rules 10 \
  --focus Ap
```

`--focus` est répétable. Sans `--focus`, les `N` premiers vertex sont affichés.
Le dump est effectué avant la validation MARTY : il reste donc disponible pour
un modèle contenant des ghosts ou une autre fonctionnalité non prise en charge.

Pour une conversion réussie, le manifeste contient aussi pour chaque vertex
les champs `color`, `lorentz` et `couplings`. Le vérificateur C++ généré peut
enfin afficher la règle effectivement enregistrée dans MARTY :

```bash
./verify_mymodel --dump-rules 10
./verify_mymodel --dump-rules 10 --particle Zp
```

Cette dernière sortie utilise directement `mty::FeynmanRule::operator<<` et
permet donc de comparer le contenu UFO avec l'expression MARTY runtime.

## Vérification syntaxique C++

Après une conversion réussie, le runner peut demander au compilateur d'analyser
les fichiers générés :

```bash
PYTHONPATH=tools/ufo_to_marty \
python3 tools/ufo_to_marty/tests/external/run_real_ufo_tests.py \
  --model scalar_toy \
  --compiler g++ \
  --include /chemin/vers/marty/include \
  --include /chemin/vers/marty/dep
```

Pour le test natif complet, utiliser ensuite le vérificateur généré comme décrit
dans le README principal, ou l'intégrer au build CMake de MARTY.

## Ce qui est contrôlé

1. téléchargement, cache isolé par modèle, SHA-256 et extraction protégée contre les traversées de chemin ;
2. détection automatique du répertoire UFO ;
3. conversion temporaire et non destructive des syntaxes UFO Python 2, si nécessaire ;
4. exécution du chargeur dans le processus isolé de l'importeur ;
5. nombres minimaux de particules, paramètres, couplages, structures de Lorentz et vertex ;
6. particules et PDG caractéristiques du modèle ;
7. présence de vertex physiques caractéristiques ;
8. politique stricte : succès obligatoire, échec attendu avec codes précis, ou simple sonde ;
9. existence et cohérence du manifeste, des sources et du vérificateur générés ;
10. partition `vertex générés + vertex ignorés = vertex UFO` ;
11. analyse syntaxique C++ facultative.
12. dump facultatif des règles UFO et des règles MARTY runtime.

## Tests hors-ligne du runner

Les fonctions de découverte et d'extraction sont elles-mêmes testées sans réseau :

```bash
PYTHONPATH=tools/ufo_to_marty \
python3 -m unittest \
  tools/ufo_to_marty/tests/external/test_external_runner.py -v
```

## Compatibilité avec les UFO Python 2

Les modèles historiques HeavyN et certains UFO NLO utilisent encore des
constructions telles que `raise UFOError, message`. Le runner n'altère pas les
archives extraites : le loader crée une copie temporaire, applique les
transformations nécessaires et indique le résultat sur la ligne
`loader_completed`. Le rapport JSON contient aussi `legacy_python_patch` avec
les fichiers et le nombre de transformations.

Le cache est désormais rangé dans `<cache>/<model_id>/<archive>`. Cela évite la
collision entre plusieurs dépôts GitHub dont l'archive porte le même nom, par
exemple `main.zip`. Les anciens fichiers directement présents à la racine du
cache sont ignorés.
