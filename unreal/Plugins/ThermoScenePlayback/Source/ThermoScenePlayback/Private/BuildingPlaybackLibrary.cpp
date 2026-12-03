#include "BuildingPlaybackLibrary.h"
#include "Modules/ModuleManager.h"

IMPLEMENT_MODULE(FDefaultModuleImpl, ThermoScenePlayback)

bool UBuildingPlaybackLibrary::SampleBuildingTemperature(UDataTable* Table, float Hour,
    FBuildingTemperatureRow& Sample)
{
    Sample = FBuildingTemperatureRow();
    if (!Table || Table->GetRowStruct() != FBuildingTemperatureRow::StaticStruct() ||
        !FMath::IsFinite(Hour)) return false;
    TArray<FBuildingTemperatureRow*> Rows;
    Table->GetAllRows<FBuildingTemperatureRow>(TEXT("Building playback"), Rows);
    if (Rows.Num() < 2) return false;
    for (const auto* R : Rows)
    {
        if (!R || !FMath::IsFinite(R->Hour) || !FMath::IsFinite(R->EastC) ||
            !FMath::IsFinite(R->SouthC) || !FMath::IsFinite(R->WestC) ||
            !FMath::IsFinite(R->NorthC) || !FMath::IsFinite(R->RoofC) ||
            !FMath::IsFinite(R->GroundC) || !FMath::IsFinite(R->AirC)) return false;
    }
    Rows.Sort([](const FBuildingTemperatureRow& A, const FBuildingTemperatureRow& B)
        { return A.Hour < B.Hour; });
    for (int32 I=1; I<Rows.Num(); ++I)
        if (Rows[I]->Hour <= Rows[I-1]->Hour) return false;
    if (Hour < Rows[0]->Hour || Hour > Rows.Last()->Hour) return false;
    for (int32 I=1; I<Rows.Num(); ++I)
    {
        const auto& A = *Rows[I-1];
        const auto& B = *Rows[I];
        if (Hour > B.Hour) continue;
        const float W = (Hour-A.Hour)/(B.Hour-A.Hour);
        Sample.Hour = Hour;
        Sample.EastC = FMath::Lerp(A.EastC,B.EastC,W);
        Sample.SouthC = FMath::Lerp(A.SouthC,B.SouthC,W);
        Sample.WestC = FMath::Lerp(A.WestC,B.WestC,W);
        Sample.NorthC = FMath::Lerp(A.NorthC,B.NorthC,W);
        Sample.RoofC = FMath::Lerp(A.RoofC,B.RoofC,W);
        Sample.GroundC = FMath::Lerp(A.GroundC,B.GroundC,W);
        Sample.AirC = FMath::Lerp(A.AirC,B.AirC,W);
        return true;
    }
    return false;
}
