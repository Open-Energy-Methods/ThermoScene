#pragma once
#include "CoreMinimal.h"
#include "GameFramework/Actor.h"
#include "ThermoSurfacePlaybackActor.generated.h"

class UProceduralMeshComponent;
class UMaterialInterface;
class UMaterialInstanceDynamic;

UENUM(BlueprintType)
enum class EThermoSurfaceDisplay : uint8
{
    PhysicalTemperature,
    ApparentBlackbodyTemperature,
    LeavingBandRadiance
};

UCLASS(BlueprintType, Blueprintable)
class THERMOSCENESURFACEPLAYBACK_API AThermoSurfacePlaybackActor : public AActor
{
    GENERATED_BODY()
public:
    AThermoSurfacePlaybackActor();
    UPROPERTY(VisibleAnywhere, BlueprintReadOnly, Category="ThermoScene") TObjectPtr<UProceduralMeshComponent> SurfaceMesh;
    // Opaque, unlit, two-sided material with a Vector Parameter named ThermalColor connected to Emissive Color.
    UPROPERTY(EditAnywhere, BlueprintReadOnly, Category="ThermoScene") TObjectPtr<UMaterialInterface> ThermalMaterial;
    UPROPERTY(EditAnywhere, BlueprintReadOnly, Category="ThermoScene") FString PayloadRelativeToContent = TEXT("ThermoScene/Generated/EP10A_SurfacePlayback.json");
    UPROPERTY(EditAnywhere, BlueprintReadOnly, Category="ThermoScene") EThermoSurfaceDisplay DisplayMode = EThermoSurfaceDisplay::PhysicalTemperature;
    UPROPERTY(EditAnywhere, BlueprintReadOnly, Category="ThermoScene", meta=(ClampMin="600", ClampMax="86400")) float PlaybackTimeSeconds = 43200.0f;
    UPROPERTY(EditAnywhere, BlueprintReadWrite, Category="ThermoScene", meta=(ClampMin="0.0")) float SimulatedSecondsPerRealSecond = 600.0f;
    UPROPERTY(EditAnywhere, BlueprintReadWrite, Category="ThermoScene") bool bPlaying = false;
    UPROPERTY(EditAnywhere, BlueprintReadWrite, Category="ThermoScene") bool bLoop = true;
    UPROPERTY(VisibleAnywhere, BlueprintReadOnly, Transient, Category="ThermoScene") bool bLoaded = false;
    UPROPERTY(VisibleAnywhere, BlueprintReadOnly, Transient, Category="ThermoScene") FString LoadStatus;
    UPROPERTY(VisibleAnywhere, BlueprintReadOnly, Transient, Category="ThermoScene") TArray<FString> SurfaceIds;
    UFUNCTION(CallInEditor, Category="ThermoScene") void RebuildPreview();
    UFUNCTION(BlueprintCallable, Category="ThermoScene") bool LoadPlayback();
    UFUNCTION(BlueprintCallable, Category="ThermoScene") bool SetPlaybackTime(float Seconds);
    UFUNCTION(BlueprintCallable, Category="ThermoScene") void SetDisplayMode(EThermoSurfaceDisplay Mode);
    // Exact IDs, no actor-average substitution. Returns false outside recorded times or for unmapped geometry.
    UFUNCTION(BlueprintCallable, Category="ThermoScene") bool GetSurfaceSample(const FString& SurfaceId, float Seconds, float& PhysicalC, float& ApparentC, float& LeavingRadiance) const;
    virtual void Tick(float DeltaSeconds) override;
protected:
    virtual void BeginPlay() override;
private:
    TArray<double> Times;
    TArray<double> Physical, Apparent, Radiance;
    UPROPERTY(Transient) TArray<TObjectPtr<UMaterialInstanceDynamic>> SectionMaterials;
    bool Fail(const FString& Reason);
    bool Sample(int32 Surface, float Seconds, float& P, float& A, float& L) const;
    void UpdateColors();
};
