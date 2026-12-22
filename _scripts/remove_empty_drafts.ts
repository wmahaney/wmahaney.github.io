// Run by Quarto after each build (see "post-render" in _quarto.yml).
// With draft-mode "gone", Quarto writes each draft page as an empty <html> element.
// Delete those files, and any folder left empty, so the address gives the 404 page.
const output = Deno.env.get("QUARTO_PROJECT_OUTPUT_DIR") || "_site";

function clean(dir: string): void {
  for (const entry of Deno.readDirSync(dir)) {
    const path = `${dir}/${entry.name}`;
    if (entry.isDirectory) {
      clean(path);
      if ([...Deno.readDirSync(path)].length === 0) Deno.removeSync(path);
    } else if (entry.name.endsWith(".html") && Deno.statSync(path).size < 500) {
      const body = Deno.readTextFileSync(path).replace(/<!DOCTYPE[^>]*>/i, "").trim();
      if (/^<html[^>]*>\s*<\/html>$/i.test(body)) Deno.removeSync(path);
    }
  }
}

clean(output);
