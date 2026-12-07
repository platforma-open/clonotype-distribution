import type { BlockParams } from "@platforma-open/milaboratories.spatiotemporal-analysis.kind";
import type { BlockData } from "./types";

/**
 * Inverse of the kind's init-params contract: every field a user sets by hand. `subtitleLabel` is
 * display text the UI copies from the result pool, so it is never templated.
 */
export function deriveTemplateParams(data: BlockData): BlockParams {
  return {
    abundanceRef: data.abundanceRef,
    filterRef: data.filterRef,
    calculationMode: data.calculationMode,
    subjectColumnRef: data.subjectColumnRef,
    groupingColumnRef: data.groupingColumnRef,
    temporalColumnRef: data.temporalColumnRef,
    timepointOrder: data.timepointOrder,
    normalization: data.normalization,
    presenceThreshold: data.presenceThreshold,
    minAbundanceThreshold: data.minAbundanceThreshold,
    minSubjectCount: data.minSubjectCount,
    topN: data.topN,
    customBlockLabel: data.customBlockLabel,
  };
}

/**
 * Puts the params onto block data. Every setting comes from the params, and one they leave out is
 * set to its default; the table and graph states are kept. `subtitleLabel` names the chosen
 * subject, grouping and temporal columns: it is kept while they stay the same and cleared when the
 * params change them, for the UI to fill in again.
 */
export function applyParams(data: BlockData, params: BlockParams): BlockData {
  const sameColumns =
    params.subjectColumnRef === data.subjectColumnRef &&
    params.groupingColumnRef === data.groupingColumnRef &&
    params.temporalColumnRef === data.temporalColumnRef;
  return {
    ...data,
    customBlockLabel: params.customBlockLabel ?? "",
    subtitleLabel: sameColumns ? data.subtitleLabel : "",
    abundanceRef: params.abundanceRef,
    filterRef: params.filterRef,
    calculationMode: params.calculationMode ?? "population",
    groupingColumnRef: params.groupingColumnRef,
    temporalColumnRef: params.temporalColumnRef,
    timepointOrder: params.timepointOrder ?? [],
    subjectColumnRef: params.subjectColumnRef,
    normalization: params.normalization ?? "relative-frequency",
    presenceThreshold: params.presenceThreshold ?? 0,
    minAbundanceThreshold: params.minAbundanceThreshold ?? 0,
    minSubjectCount: params.minSubjectCount ?? 1,
    topN: params.topN ?? 20,
  };
}
