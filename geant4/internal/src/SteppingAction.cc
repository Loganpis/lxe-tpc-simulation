//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
/// \file SteppingAction.cc
/// \brief Implementation of the B1::SteppingAction class

#include "SteppingAction.hh"

#include "DetectorConstruction.hh"
#include "EventAction.hh"

#include "G4Event.hh"
#include "G4LogicalVolume.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4ParticleDefinition.hh"

namespace B1
{

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

SteppingAction::SteppingAction(EventAction* eventAction) : fEventAction(eventAction) {}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void SteppingAction::UserSteppingAction(const G4Step* step)
{
  if (!fScoringVolume) {
    const auto detConstruction = static_cast<const DetectorConstruction*>(
      G4RunManager::GetRunManager()->GetUserDetectorConstruction());
    fScoringVolume = detConstruction->GetScoringVolume();
  }

  // get volume of the current step
  G4LogicalVolume* volume =
    step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetLogicalVolume();

  // check if we are in scoring volume
  if (volume != fScoringVolume) return;

  // collect energy deposited in this step
  G4double edepStep = step->GetTotalEnergyDeposit();
  fEventAction->AddEdep(edepStep);

    // Only record steps depositing positive energy in LXe.
    if (edepStep <= 0.) return;

    // Global Geant4 positions at both step boundaries.
    const auto prePosition =
        step->GetPreStepPoint()->GetPosition();
    const auto postPosition =
        step->GetPostStepPoint()->GetPosition();

    // Photoelectric gamma absorption occurs at the
    // endpoint of the gamma transport step.
    const auto* definingProcess =
        step->GetPostStepPoint()->GetProcessDefinedStep();

    const G4bool isPhotoelectricGamma =
        step->GetTrack()->GetDefinition()->GetPDGEncoding() == 22 &&
        definingProcess != nullptr &&
        definingProcess->GetProcessName() == "phot";

    // Other deposits retain the midpoint approximation.
    const auto position = isPhotoelectricGamma
        ? postPosition
        : 0.5 * (prePosition + postPosition);

    const auto* event =
        G4RunManager::GetRunManager()->GetCurrentEvent();

    const auto* track = step->GetTrack();

    auto* analysis = G4AnalysisManager::Instance();

    // Ntuple 1: deposits
    analysis->FillNtupleIColumn(1, 0, event->GetEventID());
    analysis->FillNtupleIColumn(1, 1, track->GetTrackID());
    analysis->FillNtupleDColumn(1, 2, position.x() / mm);
    analysis->FillNtupleDColumn(1, 3, position.y() / mm);
    analysis->FillNtupleDColumn(1, 4, position.z() / mm);
    analysis->FillNtupleDColumn(1, 5, edepStep / MeV);

    // Particle identity and ancestry
    analysis->FillNtupleIColumn(
        1, 6, track->GetDefinition()->GetPDGEncoding()
    );
    analysis->FillNtupleIColumn(
        1, 7, track->GetParentID()
    );

    // Kinetic energies before and after this step
    analysis->FillNtupleDColumn(
        1, 8, step->GetPreStepPoint()->GetKineticEnergy() / MeV
    );
    analysis->FillNtupleDColumn(
        1, 9, step->GetPostStepPoint()->GetKineticEnergy() / MeV
    );

    // Process that originally created the track
    const auto* creator = track->GetCreatorProcess();
    const G4String creatorName = creator
        ? creator->GetProcessName()
        : (track->GetParentID() == 0 ? "primary" : "unknown");

    analysis->FillNtupleSColumn(1, 10, creatorName);

    // Process defining the endpoint of this step
    const auto* stepProcess =
        step->GetPostStepPoint()->GetProcessDefinedStep();

    const G4String stepName = stepProcess
        ? stepProcess->GetProcessName()
        : "unknown";

    analysis->FillNtupleSColumn(1, 11, stepName);

    analysis->FillNtupleDColumn(
        1, 12, step->GetStepLength() / mm
    );

    // Step-boundary positions, in global coordinates.
    analysis->FillNtupleDColumn(1, 13, prePosition.x() / mm);
    analysis->FillNtupleDColumn(1, 14, prePosition.y() / mm);
    analysis->FillNtupleDColumn(1, 15, prePosition.z() / mm);

    analysis->FillNtupleDColumn(1, 16, postPosition.x() / mm);
    analysis->FillNtupleDColumn(1, 17, postPosition.y() / mm);
    analysis->FillNtupleDColumn(1, 18, postPosition.z() / mm);

    // 1 = gamma photoelectric endpoint; 0 = midpoint.
    analysis->FillNtupleIColumn(
        1, 19, isPhotoelectricGamma ? 1 : 0
    );

    analysis->AddNtupleRow(1);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

}  // namespace B1
