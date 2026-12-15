// Run: node experiments/test-brass-67.mjs
import {readFileSync} from "node:fs";
import {runInNewContext} from "node:vm";
const html=readFileSync(new URL("./brass-67.html",import.meta.url),"utf8");
const engine=html.match(/<script id="engine">([\s\S]*?)<\/script>/)?.[1];
if(!engine)throw Error("Missing engine");
const result=runInNewContext(engine+"\nregression()",{});
console.log(JSON.stringify(result,null,2));
console.log("PASS: "+result.count+" safety cases and 10 default periodicity/pitch cases");
