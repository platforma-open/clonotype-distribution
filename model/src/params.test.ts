import type { BlockParams } from "@platforma-open/milaboratories.spatiotemporal-analysis.kind";
import {
  createColumnValueId,
  createDefaultPTableParams,
  createGlobalPObjectId,
  createPlDataTableStateV2,
} from "@platforma-sdk/model";
import { describe, expect, test } from "vitest";
import { blockDataModel } from "./dataModel";
import { applyParams, deriveTemplateParams } from "./params";
import type { BlockData } from "./types";

const defaults = (): BlockData => blockDataModel.getDefaultData().data;

/** Params as the block receives them: they cross a JSON boundary, which drops undefined keys. */
const viaJson = <T>(value: T): T => JSON.parse(JSON.stringify(value)) as T;

const column = (blockId: string, name: string) => createGlobalPObjectId(blockId, name);
const timepoints = (temporal: ReturnType<typeof column>, values: string[]) =>
  values.map((value) => createColumnValueId({ column: temporal, value }));

const donor = column("samples", "pf.metadata.donor");
const tissue = column("samples", "pf.metadata.tissue");
const timepoint = column("samples", "pf.metadata.timepoint");
const visit = column("samples", "pf.metadata.visit");

/** Every setting picked, the subtitle filled in by the UI, the view states left as created. */
function filled(): BlockData {
  return {
    ...defaults(),
    customBlockLabel: "Lung vs blood",
    subtitleLabel: "Tissue, Timepoint, Donor",
    abundanceRef: column("mixcr", "pf.abundance0"),
    filterRef: column("labeling", "pf.subset.igg"),
    calculationMode: "intra-subject",
    subjectColumnRef: donor,
    groupingColumnRef: tissue,
    temporalColumnRef: timepoint,
    // Not in natural order: the user reordered them.
    timepointOrder: timepoints(timepoint, ["Day 28", "Day 0", "Day 7"]),
    normalization: "clr",
    presenceThreshold: 0.01,
    minAbundanceThreshold: 5,
    minSubjectCount: 3,
    topN: 50,
  };
}

/** The filled data after the user has worked with its table and graphs. */
function withViewState(): BlockData {
  const data = filled();
  return {
    ...data,
    tableState: {
      ...createPlDataTableStateV2(),
      pTableParams: { ...createDefaultPTableParams(), sourceId: "main-table" },
    },
    heatmapState: { ...data.heatmapState, title: "Clonotypes by tissue", currentTab: "axes" },
    temporalLineState: {
      ...data.temporalLineState,
      layersSettings: { curve: { smoothing: true } },
    },
    prevalenceHistogramState: {
      ...data.prevalenceHistogramState,
      currentTab: "layers",
      layersSettings: { bar: { fillColor: "#d55e00" } },
    },
  };
}

/** Params a template carries: every setting, as exported from another project. */
const fullParams: BlockParams = {
  abundanceRef: column("mixcr-2", "pf.abundance1"),
  filterRef: column("labeling-2", "pf.subset.iga"),
  calculationMode: "intra-subject",
  subjectColumnRef: column("samples-2", "pf.metadata.donor"),
  groupingColumnRef: column("samples-2", "pf.metadata.tissue"),
  temporalColumnRef: column("samples-2", "pf.metadata.timepoint"),
  timepointOrder: timepoints(column("samples-2", "pf.metadata.timepoint"), ["V1", "V2", "V3"]),
  normalization: "clr",
  presenceThreshold: 0.05,
  minAbundanceThreshold: 2.5,
  minSubjectCount: 2,
  topN: 10,
  customBlockLabel: "Cohort B",
};

/** Params of a half-configured block: the abundance and the temporal column only. */
const partialParams: BlockParams = {
  abundanceRef: column("mixcr", "pf.abundance0"),
  temporalColumnRef: visit,
  timepointOrder: timepoints(visit, ["Screening", "Week 4"]),
};

const dataCases: [string, () => BlockData][] = [
  ["the defaults", defaults],
  ["fully filled data", filled],
  ["filled data with table and graph state", withViewState],
];

const paramsCases: [string, BlockParams][] = [
  ["no params", {}],
  ["params of a half-configured block", partialParams],
  ["params of a fully configured block", fullParams],
  ["the params of the filled data", deriveTemplateParams(filled())],
];

describe("templateParams after applyParams does not depend on the data written onto", () => {
  describe.each(dataCases)("%s", (_label, data) => {
    test.each(paramsCases)("%s", (_paramsLabel, params) => {
      const p = viaJson(params);
      expect(viaJson(deriveTemplateParams(applyParams(data(), p)))).toEqual(
        viaJson(deriveTemplateParams(applyParams(defaults(), p))),
      );
    });
  });
});

describe("applyParams with the data's own params gives the data back", () => {
  test.each(dataCases)("%s", (_label, data) => {
    expect(applyParams(data(), viaJson(deriveTemplateParams(data())))).toEqual(data());
  });
});

describe("applyParams", () => {
  test.each(paramsCases)("on the defaults gives what init gave for %s", (_label, params) => {
    const p = viaJson(params);
    expect(applyParams(defaults(), p)).toEqual(initFromParams(p));
  });

  test("with no params gives the defaults", () => {
    expect(applyParams(defaults(), {})).toEqual(defaults());
  });

  test("sets a setting the params leave out to its default, not to the current value", () => {
    const applied = applyParams(filled(), viaJson(partialParams));
    expect(applied).toEqual({
      ...defaults(),
      ...viaJson(partialParams),
      subtitleLabel: "",
    });
  });

  test("keeps the table and graph state", () => {
    const data = withViewState();
    const applied = applyParams(data, viaJson(fullParams));
    expect(applied.tableState).toEqual(data.tableState);
    expect(applied.heatmapState).toEqual(data.heatmapState);
    expect(applied.temporalLineState).toEqual(data.temporalLineState);
    expect(applied.prevalenceHistogramState).toEqual(data.prevalenceHistogramState);
  });

  test("keeps the subtitle while the subject, grouping and temporal columns stay", () => {
    const params = viaJson({
      ...deriveTemplateParams(filled()),
      topN: 5,
      normalization: undefined,
    });
    expect(applyParams(filled(), params).subtitleLabel).toBe("Tissue, Timepoint, Donor");
  });

  test.each(["subjectColumnRef", "groupingColumnRef", "temporalColumnRef"] as const)(
    "clears the subtitle when the params change %s, for the UI to fill in",
    (field) => {
      const params = viaJson({ ...deriveTemplateParams(filled()), [field]: visit });
      expect(applyParams(filled(), params).subtitleLabel).toBe("");
    },
  );
});

// Internals

/** How `init` built the data from params before the model declared `applyParams`. */
function initFromParams(params: BlockParams): BlockData {
  return {
    ...defaults(),
    customBlockLabel: params?.customBlockLabel ?? "",
    subtitleLabel: "",
    abundanceRef: params?.abundanceRef,
    filterRef: params?.filterRef,
    calculationMode: params?.calculationMode ?? ("population" as const),
    groupingColumnRef: params?.groupingColumnRef,
    temporalColumnRef: params?.temporalColumnRef,
    timepointOrder: params?.timepointOrder ?? [],
    subjectColumnRef: params?.subjectColumnRef,
    normalization: params?.normalization ?? ("relative-frequency" as const),
    presenceThreshold: params?.presenceThreshold ?? 0,
    minAbundanceThreshold: params?.minAbundanceThreshold ?? 0,
    minSubjectCount: params?.minSubjectCount ?? 1,
    topN: params?.topN ?? 20,
  };
}
