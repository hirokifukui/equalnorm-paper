import Lake
open Lake DSL

/- equalnorm_paper -- standalone Lake project for the ten kernel-checked identities (GPT R25 P2 items 20-23).
   toolchain: lean-toolchain (v4.31.0-rc1); mathlib pinned by commit in this file and in lake-manifest.json.
   Build: `lake exe cache get` (downloads the prebuilt mathlib oleans) then `lake build` or
   `lake env lean Main/Core/CoreD_identities.lean` and `lake env lean Main/Core/CoreD2_contact_section.lean`;
   each file ends with #print axioms lines whose expected output is [propext, Quot.sound] (subset of the standard three). -/
package «equalnorm_lean» where
  leanOptions := #[⟨`autoImplicit, false⟩]

require mathlib from git "https://github.com/leanprover-community/mathlib4" @ "d568c8c09630de097a046763c17b9ea99f95f950"

@[default_target]
lean_lib «Main» where
  roots := #[`Main.Core.CoreD_identities, `Main.Core.CoreD2_contact_section]
