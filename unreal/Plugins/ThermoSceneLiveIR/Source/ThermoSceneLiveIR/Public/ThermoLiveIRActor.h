#pragma once
#include "CoreMinimal.h"
#include "GameFramework/Actor.h"
#include <atomic>
#include "ThermoLiveIRActor.generated.h"
class UTexture2D;
class UGameViewportClient;
class SWidget;
struct FSlateBrush;
struct FTSIRReceiver;
UCLASS(BlueprintType, Blueprintable)
class THERMOSCENELIVEIR_API AThermoLiveIRActor : public AActor {
    GENERATED_BODY()
public:
    AThermoLiveIRActor();
    virtual ~AThermoLiveIRActor() override;
    virtual void BeginPlay() override;
    virtual void EndPlay(const EEndPlayReason::Type Reason) override;
    virtual void Tick(float DeltaSeconds) override;
    UPROPERTY(EditAnywhere,BlueprintReadWrite,Category="Live IR") float LowC=5;
    UPROPERTY(EditAnywhere,BlueprintReadWrite,Category="Live IR") float HighC=35;
    UPROPERTY(EditAnywhere,BlueprintReadWrite,Category="Live IR") bool bGrayscale=false;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") TObjectPtr<UTexture2D> ThermalTexture;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") FString Status=TEXT("WAITING");
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") int64 AcceptedFrames=0;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") int64 CompletedUploads=0;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") int64 SkippedFrames=0;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") int64 RejectedFrames=0;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") float ReceiveFPS=0;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") float AgeMs=-1;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") float MinC=0;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") float MaxC=0;
    UPROPERTY(VisibleAnywhere,BlueprintReadOnly,Transient,Category="Live IR") float MeanC=0;
    UFUNCTION(BlueprintCallable,Category="Live IR") bool SetDisplayRange(float Low,float High);
    UFUNCTION(BlueprintCallable,Category="Live IR") bool GetPixel(int32 X,int32 Y,int32& RawCode,float& CandidateC) const;
    bool IsFresh() const;
    void SetHover(int32 X,int32 Y){HoverX=X;HoverY=Y;}
private:
    TSharedPtr<FTSIRReceiver> Receiver;
    TArray<uint16> Codes;
    uint64 Session=0,Sequence=0,LastStamp=0;
    uint32 Source=0;
    uint64 ExaminedSession=0,ExaminedSequence=0;
    double LastReceive=0,RateStart=0,NextOpen=0,NextLog=0;
    int64 RateCount=0,RateUploadCount=0;
    float UploadFPS=0;
    int32 HoverX=-1,HoverY=-1;
    TSharedPtr<SWidget> Overlay;
    TSharedPtr<FSlateBrush> Brush;
    TWeakObjectPtr<UGameViewportClient> Viewport;
    void BuildOverlay();
    TSharedPtr<std::atomic<bool>,ESPMode::ThreadSafe> Pending;
    void Upload();
    void RefreshStatus(double Now);
    FText InfoText() const;
    FText PixelText() const;
};
