# Result 002 — Visual annotation versus metric radius classes

## Dataset

Formation: Zeals Knoll crop circle, reported 5 July 2026  
Digitized geometry: `data/circles_drag_60.csv`  
Visual annotation: `data/visual_classes.csv`  
Number of circles: 60

## Main result

A 9-colour human visual annotation strongly recovers the 5-class metric radius vocabulary derived from measured circle radii.

Association strength:

```text
Cramer's V = 0.916
````

This indicates that the visual annotation is not arbitrary. It is strongly aligned with measured radius classes, while also subdividing some metric classes into finer visual/functional groups.

## Metric radius vocabulary

| Metric class | Count | Mean radius px |
| ------------ | ----: | -------------: |
| A            |    15 |         25.626 |
| B            |    10 |         34.599 |
| C            |     8 |         44.915 |
| D            |    20 |         52.300 |
| E            |     7 |         76.802 |

## Visual-to-metric structure

The visual classes mostly refine the metric classes:

```text
A → brown / black / pink
B → purple / white
C → mostly green, with some yellow transition cases
D → mostly yellow
E → blue / red
```

Seven of the nine visual classes map purely to a single metric class. The only mixed visual classes are green and yellow, which occur near radius-class transition regions.

## Interpretation

The result supports a two-level classification:

```text
Level 1: metric radius class A–E
Level 2: visual/perceptual subclass
```

The visual classification should not replace the metric radius vocabulary, but it may capture additional structure such as local role, boundary function, density, or perceptual grouping.

This is a validation result, not a decoding claim.