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
/// \file EventAction.cc
/// \brief Implementation of the B1::EventAction class

#include "EventAction.hh"

#include "RunAction.hh"
#include "G4Event.hh"
#include "G4PrimaryVertex.hh"
#include "G4PrimaryParticle.hh"
#include "G4ThreeVector.hh"
#include "G4Exception.hh"
#include "G4SystemOfUnits.hh"
#include "G4ios.hh"
#include "G4AnalysisManager.hh"
namespace B1
{

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

EventAction::EventAction(RunAction* runAction) : fRunAction(runAction) {}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void EventAction::BeginOfEventAction(const G4Event*)
{
  fEdep = 0.;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void EventAction::EndOfEventAction(const G4Event* event)
{
  // Preserve existing run statistics
  fRunAction->AddEdep(fEdep);

auto analysis = G4AnalysisManager::Instance();

analysis->FillNtupleIColumn(0, 0, event->GetEventID());
analysis->FillNtupleDColumn(0, 1, fEdep / MeV);

    const auto* vertex = event->GetPrimaryVertex(0);
    const auto* primary =
        vertex ? vertex->GetPrimary(0) : nullptr;

    if (!vertex || !primary) {
        G4Exception(
            "EventAction::EndOfEventAction",
            "MissingPrimary",
            FatalException,
            "Primary vertex or particle is missing."
        );
        return;
    }

    const G4ThreeVector momentum(
        primary->GetPx(),
        primary->GetPy(),
        primary->GetPz()
    );

    const G4ThreeVector direction = momentum.unit();

    analysis->FillNtupleDColumn(
        0, 2, vertex->GetX0()/mm
    );

    analysis->FillNtupleDColumn(
        0, 3, vertex->GetY0()/mm
    );

    analysis->FillNtupleDColumn(
        0, 4, vertex->GetZ0()/mm
    );

    analysis->FillNtupleDColumn(
        0, 5, direction.x()
    );

    analysis->FillNtupleDColumn(
        0, 6, direction.y()
    );

    analysis->FillNtupleDColumn(
        0, 7, direction.z()
    );

    analysis->FillNtupleDColumn(
        0, 8, primary->GetKineticEnergy()/MeV
    );

    analysis->AddNtupleRow(0);

  // Record deposited energy for each event (MeV)
  G4cout << "EVENT_EDEP_MEV,"
         << event->GetEventID() << ","
         << fEdep / MeV << G4endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

}  // namespace B1
