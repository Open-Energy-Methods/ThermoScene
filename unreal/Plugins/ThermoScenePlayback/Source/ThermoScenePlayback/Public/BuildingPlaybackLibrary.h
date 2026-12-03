#pragma once
#include "CoreMinimal.h"
#include "Engine/DataTable.h"
#include "Kismet/BlueprintFunctionLibrary.h"
#include "BuildingPlaybackLibrary.generated.h"

// Physical surface temperature (degrees Celsius), not infrared apparent temperature.
USTRUCT(BlueprintType)
struct THERMOSCENEPLAYBACK_API FBuildingTemperatureRow : public FTableRowBase
{
    GENERATED_BODY()
    UPROPERTY(EditAnywhere, BlueprintReadWrite) float Hour = 0;
    UPROPERTY(EditAnywhere, BlueprintReadWrite) float EastC = 0;
    UPROPERTY(EditAnywhere, BlueprintReadWrite) float SouthC = 0;
    UPROPERTY(EditAnywhere, BlueprintReadWrite) float WestC = 0;
    UPROPERTY(EditAnywhere, BlueprintReadWrite) float NorthC = 0;
    UPROPERTY(EditAnywhere, BlueprintReadWrite) float RoofC = 0;
    UPROPERTY(EditAnywhere, BlueprintReadWrite) float GroundC = 0;
    UPROPERTY(EditAnywhere, BlueprintReadWrite) float AirC = 0;
};

UCLASS()
class THERMOSCENEPLAYBACK_API UBuildingPlaybackLibrary : public UBlueprintFunctionLibrary
{
    GENERATED_BODY()
public:
    // Returns false for malformed data or time outside recorded samples. Linear interpolation
    // is visualization only, not a physical solution between the samples.
    UFUNCTION(BlueprintCallable, Category="ThermoScene|Building")
    static bool SampleBuildingTemperature(UDataTable* Table, float Hour,
        FBuildingTemperatureRow& Sample);
};
