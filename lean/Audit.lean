import HubbardPair
import Lean.Util.CollectAxioms

open Lean Elab Command

-- Check every declaration in the project modules, including private proof helpers.
run_cmd
  let env ← getEnv
  let allowed := #[``propext, ``Classical.choice, ``Quot.sound]
  for mod in env.header.modules do
    if `HubbardPair |>.isPrefixOf mod.module then
      let some idx := env.getModuleIdx? mod.module | throwError "Missing module {mod.module}"
      let decls := env.header.moduleData[idx]!.constants
      for decl in decls do
        if decl matches .axiomInfo _ then
          throwError "Project axiom {decl.name}"
        let axioms ← Lean.collectAxioms decl.name
        let unexpected := axioms.filter (fun ax => !allowed.contains ax)
        unless unexpected.isEmpty do
          throwError "{decl.name} uses {unexpected}"
      logInfo m!"{mod.module}: checked {decls.size} declarations"

#check @HubbardPair.Model.kernel_pos_on_zone_iff
#check @HubbardPair.Model.coefficient_eq_zero_iff
#check HubbardPair.closure_without_pointwise_vanishing
