// After building workflow, with PL_ADDRESS set to a local Platforma backend:
// pnpm --dir test exec vitest run --config golden/vitest.config.mts
// The same headers and rows were verified against both export builders in 67436b2.
import { ML, awaitStableState, tplTest } from "@platforma-sdk/test";
import { deepStrictEqual, strictEqual } from "node:assert";

const sample = { name: "pl7.app/sampleId", type: "String" };
const key = { name: "pl7.app/vdj/clonotypeKey", type: "String" };
const specs = {
  group: { kind: "PColumn", name: "group", valueType: "Int", axesSpec: [sample] },
  abundance: {
    kind: "PColumn",
    name: "pl7.app/vdj/readCount",
    valueType: "Int",
    axesSpec: [sample, key],
  },
  subset: {
    kind: "PColumn",
    name: "pl7.app/tag",
    valueType: "Int",
    axesSpec: [key],
    annotations: { "pl7.app/isSubset": "true" },
  },
};

// Compare the actual TSV before analysis. A shared key must survive in both samples.
tplTest(
  "abundance export with and without a subset",
  { timeout: 360000 },
  async ({ helper, driverKit }) => {
    const result = await helper.renderTemplate(
      false,
      { type: "from-file", path: "../workflow/dist/tengo/tpl/test.export-abundance.test.plj.gz" },
      ["plain", "filtered"],
      (tx) => {
        const column = (keyLength: number, data: Record<string, number>) => {
          const ref = tx.createStruct(
            { name: "PColumnData/Json", version: "1" },
            JSON.stringify({ keyLength, data }),
          );
          tx.lockInputs(ref);
          return ref;
        };
        return {
          specs: tx.createValue(ML.Pl.JsonObject, JSON.stringify(specs)),
          group: column(1, { '["s1"]': 9 }),
          abundance: column(2, {
            '["s1","k1"]': 10,
            '["s1","k2"]': 5,
            '["s2","k2"]': 3,
            '["s2","k3"]': 7,
          }),
          subset: column(1, { '["k2"]': 1, '["k3"]': 1, '["k4"]': 1 }),
        };
      },
    );

    const checkRows = async (output: "plain" | "filtered", expected: string[]) => {
      const handle = await awaitStableState(
        result.computeOutput(output, (acc, ctx) =>
          acc ? driverKit.blobDriver.getOnDemandBlob(acc.persist(), ctx).handle : undefined,
        ),
        300000,
      );
      const [header, ...data] = (await driverKit.blobDriver.getContent(handle!))
        .toString()
        .trimEnd()
        .split("\n");
      strictEqual(header, "sampleId,elementId,abundance,grouping");
      deepStrictEqual(data.sort(), expected);
    };

    await checkRows("plain", ["s1,k1,10,9", "s1,k2,5,9", 's2,k2,3,""', 's2,k3,7,""']);
    await checkRows("filtered", ["s1,k2,5,9", "s2,k2,3,", "s2,k3,7,"]);
  },
);
