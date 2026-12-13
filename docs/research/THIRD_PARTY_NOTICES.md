# Third-party source notices

Project-owned code is under the repository MIT license. External source material and derivatives retain applicable third-party terms; the code license does not replace those terms.

## IEA EBC Annex 58 — Twin Houses Experiment 1

Strachan, P. (Creator). (2015, July 1). *Twin Houses Empirical Dataset: Experiment 1*. University of Strathclyde. [DOI](https://doi.org/10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228). The [publisher record](https://pureportal.strath.ac.uk/en/datasets/twin-houses-empirical-dataset-experiment-1/) identifies the modelling specification, supplementary archive and file structure as [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

ThermoScene adaptations include extraction, unit conversions, reconstructed boundary/network inputs, interval masks and aggregations, computed comparative metrics and new figures. These are independent research outputs, not original measurements or publisher-endorsed results. The derived Annex 58 material in `validation/annex58/experiment1/audit/` and associated reports/figures retains attribution and CC BY 4.0 terms for source-derived content. The original source archive is not distributed in this candidate.

Related publication: Strachan, P., Svehla, K., Heusler, I., & Kersken, M. (2016). Whole model empirical validation on a full-scale building. *Journal of Building Performance Simulation*. https://doi.org/10.1080/19401493.2015.1064480

## KIT FZK-Haus

Institute for Automation and Applied Informatics (IAI) / Karlsruhe Institute of Technology (KIT). *FZK Haus*, IFC4, ArchiCAD 20, `AC20-FZK-Haus.ifc`. [Source and unrestricted-use terms](https://www.ifcwiki.org/index.php?title=KIT_IFC_Examples). Attribution is requested by the source. See [geometry attribution](../../geometry/SOURCE_ATTRIBUTION.md) for the original digest. Derived geometry/thermal reference fixtures involve independent extraction and thermal modelling assumptions. The original IFC and newly generated Unreal assets are excluded.

## Runtime dependencies and excluded material

- P1 physical acquisition uses [p3-ir-camera](https://github.com/jvdillon/p3-ir-camera) as a separately acquired dependency; it is not vendored. Its upstream revision and terms must be recorded for hardware reproduction.
- Unreal Engine and its SDK are not redistributed. The source-only new plugins require the local engine and toolchain. Existing baseline content retains its applicable terms.
- Original weather archives, restricted standards, personal recordings and USB driver binaries are not included in the new source consolidation.

Source notices checked 12 December 2026. No endorsement by source authors, institutions, manufacturers or Epic Games is implied.
