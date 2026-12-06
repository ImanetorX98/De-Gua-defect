(* Shared result recorder for the De-Gua-defect verification scripts.
   Each script calls DeguaCheck[...] once per claim it verifies and DeguaFinish[...] at the end.
   If the environment variable DEGUA_RESULT names a file, the result is written there as JSON
   (atomically, via a temporary file); otherwise it is printed to stdout.
   The process exits with status 0 if every check passed and 1 otherwise. *)

$DeguaChecks = {};

(* verification/ directory (captured while this file is loaded) and the data directory:
   $DEGUA_DATA_DIR if set by the runner (fresh regeneration), otherwise the shipped verification/data. *)
$DeguaVerificationDir = ParentDirectory[DirectoryName[$InputFileName]];
DeguaDataDir[] := Module[{env = Environment["DEGUA_DATA_DIR"]},
  If[StringQ[env], env, FileNameJoin[{$DeguaVerificationDir, "data"}]]];
(* path of an input table in the data directory; a missing table stops the script at once (exit 2, no result JSON),
   instead of letting it compute with undefined symbols until the runner's timeout *)
DeguaDataFile[relPath_String] := Module[{path = FileNameJoin[{DeguaDataDir[], relPath}]},
  If[!FileExistsQ[path],
    WriteString["stderr", "ERROR missing input table ", path, " (run the producers, or the full profile)\n"]; Exit[2]];
  path];
(* write an association as JSON into the data directory, creating subfolders *)
DeguaWriteData[relPath_String, assoc_] := Module[{path = FileNameJoin[{DeguaDataDir[], relPath}]},
  Quiet[CreateDirectory[DirectoryName[path], CreateIntermediateDirectories -> True]];
  Export[path, assoc, "RawJSON"]; path];

(* id: stable check identifier; claim: LaTeX label of the manuscript claim;
   evidence: "exact" | "diagnostic"; pass: the boolean outcome; details: any expression *)
DeguaCheck[id_String, claim_String, evidence_String, pass_, details_:""] := Module[{status},
  status = If[TrueQ[pass], "pass", "fail"];
  AppendTo[$DeguaChecks, <|"id" -> id, "claim" -> claim, "evidence" -> evidence,
    "status" -> status, "details" -> ToString[details, InputForm]|>];
  WriteString["stdout", ToUpperCase[status], "  ", id, "  (", claim, ", ", evidence, ")\n"];
];

DeguaFinish[scriptId_String] := Module[{out = Environment["DEGUA_RESULT"], res, nfail, tmp},
  nfail = Count[$DeguaChecks, _?(#["status"] =!= "pass" &)];
  res = <|"schema_version" -> 1, "script" -> scriptId, "engine" -> "wolfram",
    "engine_version" -> $Version, "checks" -> $DeguaChecks,
    "n_checks" -> Length[$DeguaChecks], "n_pass" -> Length[$DeguaChecks] - nfail, "n_fail" -> nfail|>;
  If[StringQ[out],
    tmp = out <> ".tmp";
    Export[tmp, res, "RawJSON"];
    If[FileExistsQ[out], DeleteFile[out]];
    RenameFile[tmp, out],
    WriteString["stdout", ExportString[res, "RawJSON"], "\n"]];
  Exit[If[nfail == 0, 0, 1]]
];
