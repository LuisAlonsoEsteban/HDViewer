import { expect, test } from "@playwright/test";

const DATASET = process.env.HDV_DATASET ?? "Mouse brain (16um)";

// The ROI form, its running group preview and its draft survive switching tool tabs
test("group-seeded ROI keeps its state across tool tabs", async ({ page }) => {
  test.setTimeout(600_000);
  const errors: string[] = [];
  page.on("pageerror", (error) => errors.push(String(error)));

  await page.goto("/");
  await page.getByRole("button", { name: /Explore your data/ }).click();
  await page.getByRole("combobox", { name: "Example dataset" }).click();
  await page.getByRole("option", { name: DATASET }).click();
  await page.getByLabel("Generate Visium v2 pseudospots (55 µm)").uncheck();
  const firstFrame = page.waitForResponse((r) => r.url().includes("/viewport") && r.ok(), { timeout: 200_000 });
  await page.getByRole("button", { name: "Load data" }).click();
  await firstFrame;

  await page.getByRole("tab", { name: "Groups" }).click();
  await page.getByRole("combobox", { name: "Gene / metadata" }).fill("Ttr");
  await page.getByRole("option", { name: "Ttr", exact: true }).click();
  await page.getByRole("textbox", { name: "Value" }).fill("1");
  await page.getByRole("button", { name: "Add condition" }).click();
  await page.getByRole("textbox", { name: "Group name" }).fill("Plexus");
  await page.getByRole("button", { name: "Create group" }).click();
  await expect(page.getByText("Group 'Plexus' created.")).toBeVisible({ timeout: 120_000 });

  const tab = async (name: string) => page.getByRole("tab", { name, exact: true }).click();
  await tab("ROIs");
  await page.getByRole("textbox", { name: "ROI name (optional)" }).fill("Periphery");
  await page.getByRole("combobox", { name: "Geometry" }).click();
  await page.getByRole("option", { name: "Seed + radius" }).click();
  await page.getByRole("combobox", { name: "Seed source" }).click();
  await page.getByRole("option", { name: "All bins in a group" }).click();
  await page.getByRole("combobox", { name: "ROI region" }).click();
  await page.getByRole("option", { name: "ROI minus group" }).click();
  await page.getByRole("combobox", { name: "Seed group" }).click();
  await page.getByRole("option", { name: "Plexus" }).click();       // starts the preview

  // Away while the preview runs, and back
  await tab("Display");
  await tab("ROIs");
  await expect(page.getByRole("textbox", { name: "ROI name (optional)" })).toHaveValue("Periphery");
  await expect(page.getByRole("combobox", { name: "Geometry" })).toHaveValue("Seed + radius");
  await expect(page.getByRole("combobox", { name: "Seed source" })).toHaveValue("All bins in a group");
  await expect(page.getByRole("combobox", { name: "Seed group" })).toHaveValue("Plexus");
  await expect(page.getByRole("combobox", { name: "ROI region" })).toHaveValue("ROI minus group");
  await expect(page.getByText(/Combining the group's seed neighbourhoods|Draft ready/)).toBeVisible();
  await expect(page.getByText("Draft ready. Save ROI or cancel.")).toBeVisible({ timeout: 300_000 });

  // Away with a draft, back, then away while saving
  await tab("Clustering");
  await tab("ROIs");
  await expect(page.getByText("Draft ready. Save ROI or cancel.")).toBeVisible();
  await page.getByRole("button", { name: "Save ROI" }).click();
  await tab("Groups");
  await tab("ROIs");
  await expect(page.getByText(/^Periphery: [\d,]+ observations$/)).toBeVisible({ timeout: 300_000 });
  await expect(page.getByTestId("roi").filter({ hasText: "Periphery" })).toBeVisible();
  expect(errors).toEqual([]);
});
