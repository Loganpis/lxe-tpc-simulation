
#include "DetectorConstruction.hh"

#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4Material.hh"
#include "G4VisAttributes.hh"
#include "G4Colour.hh"

namespace B1
{

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  auto* nist = G4NistManager::Instance();
  const G4bool checkOverlaps = true;

  // World: 60 cm cube filled with air.
  auto* worldMaterial =
      nist->FindOrBuildMaterial("G4_AIR");

  auto* solidWorld =
      new G4Box("World", 30*cm, 30*cm, 30*cm);

  auto* logicWorld =
      new G4LogicalVolume(
          solidWorld, worldMaterial, "World");

  auto* physWorld =
      new G4PVPlacement(
          nullptr, G4ThreeVector(),
          logicWorld, "World",
          nullptr, false, 0, checkOverlaps);

  // Liquid xenon: simplified material model.
  // Density approximation at ~165 K.
  auto* xenon = nist->FindOrBuildElement("Xe");

  auto* liquidXenon =
      new G4Material(
          "LiquidXenon",
          2.9*g/cm3,
          1,
          kStateLiquid,
          165*kelvin,
          1*atmosphere);

  liquidXenon->AddElement(xenon, 1);

  // Cylindrical target:
  // Radius = 10 cm, height = 20 cm.
  auto* solidTarget =
      new G4Tubs(
          "LXeTarget",
          0*cm,
          10*cm,
          10*cm,
          0*deg,
          360*deg);

  auto* logicTarget =
      new G4LogicalVolume(
          solidTarget,
          liquidXenon,
          "LXeTarget");

  new G4PVPlacement(
      nullptr,
      G4ThreeVector(),
      logicTarget,
      "LXeTarget",
      logicWorld,
      false,
      0,
      checkOverlaps);

  // Scoring: energy deposited inside liquid xenon.
  fScoringVolume = logicTarget;

  // Visualization.
  logicWorld->SetVisAttributes(
      G4VisAttributes::GetInvisible());

  auto* targetVis =
      new G4VisAttributes(
          G4Colour(0.1, 0.7, 0.9, 0.45));

  targetVis->SetVisibility(true);
  targetVis->SetForceSolid(true);
  logicTarget->SetVisAttributes(targetVis);

  // Print target mass.
  G4cout << "LXe target mass: "
         << logicTarget->GetMass()/kg
         << " kg" << G4endl;

  return physWorld;
}

} // namespace B1

