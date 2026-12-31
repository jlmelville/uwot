import { defineConfig } from "@playwright/test";

export default defineConfig({
  testDir: "./tests",
  forbidOnly: true,
  use: {
    baseURL: "http://127.0.0.1:4189",
    channel: process.env.CHROME_CHANNEL,
    reducedMotion: "reduce",
  },
  webServer: {
    command: "python3 -m http.server 4189 --bind 127.0.0.1 --directory ../docs",
    url: "http://127.0.0.1:4189/articles/pacmap-comparison.html",
    stderr: "ignore",
  },
});
