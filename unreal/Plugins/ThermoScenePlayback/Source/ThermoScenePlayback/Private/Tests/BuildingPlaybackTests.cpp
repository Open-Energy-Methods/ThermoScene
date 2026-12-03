#include "BuildingPlaybackLibrary.h"
#if WITH_DEV_AUTOMATION_TESTS
#include "Misc/AutomationTest.h"
#include "UObject/UObjectGlobals.h"

IMPLEMENT_SIMPLE_AUTOMATION_TEST(FBuildingPlaybackValuesTest,
    "ThermoScene.Building.PlaybackValues",
    EAutomationTestFlags::EditorContext | EAutomationTestFlags::ProductFilter)

bool FBuildingPlaybackValuesTest::RunTest(const FString& Parameters)
{
    (void)Parameters;
    UDataTable* Table = NewObject<UDataTable>(GetTransientPackage());
    Table->RowStruct = FBuildingTemperatureRow::StaticStruct();
    FBuildingTemperatureRow A, B, C, Result;
    A.Hour = 9; A.EastC = 35.40f; A.SouthC = 20.01f; A.WestC = 19.58f;
    A.NorthC = 19.60f; A.RoofC = 41.63f; A.GroundC = 29.70f; A.AirC = 16.95f;
    B.Hour = 13; B.EastC = 35.97f; B.SouthC = 38.12f; B.WestC = 24.73f;
    B.NorthC = 24.06f; B.RoofC = 64.86f; B.GroundC = 49.64f; B.AirC = 22.17f;
    C.Hour = 18; C.EastC = 30.72f; C.SouthC = 36.58f; C.WestC = 43.26f;
    C.NorthC = 25.83f; C.RoofC = 47.64f; C.GroundC = 45.34f; C.AirC = 21.28f;
    Table->AddRow(FName(TEXT("Late")), C);
    Table->AddRow(FName(TEXT("Early")), A);
    Table->AddRow(FName(TEXT("Middle")), B);
    const auto Check = [this](const TCHAR* Label, float Actual, float Expected)
    {
        TestTrue(Label, FMath::IsNearlyEqual(Actual, Expected, 0.0001f));
    };
    TestTrue(TEXT("First endpoint"), UBuildingPlaybackLibrary::SampleBuildingTemperature(Table, 9, Result));
    Check(TEXT("East at 09"), Result.EastC, 35.40f);
    TestTrue(TEXT("Middle sample"), UBuildingPlaybackLibrary::SampleBuildingTemperature(Table, 13, Result));
    Check(TEXT("Roof at 13"), Result.RoofC, 64.86f);
    TestTrue(TEXT("Last endpoint"), UBuildingPlaybackLibrary::SampleBuildingTemperature(Table, 18, Result));
    Check(TEXT("West at 18"), Result.WestC, 43.26f);
    TestTrue(TEXT("Interpolated display"), UBuildingPlaybackLibrary::SampleBuildingTemperature(Table, 11, Result));
    Check(TEXT("East at 11"), Result.EastC, 35.685f);
    Check(TEXT("Air at 11"), Result.AirC, 19.56f);
    TestFalse(TEXT("Before first sample"), UBuildingPlaybackLibrary::SampleBuildingTemperature(Table, 8, Result));
    TestFalse(TEXT("After last sample"), UBuildingPlaybackLibrary::SampleBuildingTemperature(Table, 19, Result));
    TestFalse(TEXT("Null table"), UBuildingPlaybackLibrary::SampleBuildingTemperature(nullptr, 11, Result));
    Table->AddRow(FName(TEXT("DuplicateTime")), B);
    TestFalse(TEXT("Duplicate hour"), UBuildingPlaybackLibrary::SampleBuildingTemperature(Table, 11, Result));
    return true;
}
#endif
