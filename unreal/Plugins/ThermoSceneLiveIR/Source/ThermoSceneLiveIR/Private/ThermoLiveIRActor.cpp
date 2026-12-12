#include "ThermoLiveIRActor.h"
#include "P1Wire.h"
#include "Engine/Texture2D.h"
#include "Engine/GameInstance.h"
#include "Engine/GameViewportClient.h"
#include "Engine/World.h"
#include "Components/SceneComponent.h"
#include "HAL/PlatformTime.h"
#include "Misc/DateTime.h"
#include "Styling/CoreStyle.h"
#include "Styling/SlateBrush.h"
#include "Widgets/SCompoundWidget.h"
#include "Widgets/SBoxPanel.h"
#include "Widgets/Layout/SBorder.h"
#include "Widgets/Layout/SBox.h"
#include "Widgets/Images/SImage.h"
#include "Widgets/Text/STextBlock.h"
#include "Widgets/Input/SButton.h"
#include "RHITypes.h"
#include "Input/Events.h"
#include "Input/Reply.h"
#include "Windows/WindowsHWrapper.h"

DEFINE_LOG_CATEGORY_STATIC(LogThermoLiveIR,Log,All);
namespace {
constexpr wchar_t MapName[]=L"Local\\ThermoScene_P1_EP11A3_v1";
constexpr wchar_t LockName[]=L"Local\\ThermoScene_P1_EP11A3_v1_frame";
constexpr double StaleSeconds=1.0;
constexpr uint64 ClockToleranceNs=20000000ull;
uint64 NowNs(){return uint64(FDateTime::UtcNow().GetTicks()-FDateTime(1970,1,1).GetTicks())*100ull;}
}
struct FTSIRReceiver {
    HANDLE Mapping=nullptr,Mutex=nullptr;
    const uint8* View=nullptr;
    TArray<uint8> Bytes;
    FTSIRReceiver(){Bytes.SetNumUninitialized(TSIR::Size);}
    ~FTSIRReceiver(){Close();}
    void Close(){if(View){UnmapViewOfFile(View);View=nullptr;}if(Mapping){CloseHandle(Mapping);Mapping=nullptr;}if(Mutex){CloseHandle(Mutex);Mutex=nullptr;}}
    bool Open(){
        if(View)return true;
        Mapping=OpenFileMappingW(FILE_MAP_READ,0,MapName);
        if(!Mapping)return false;
        Mutex=OpenMutexW(SYNCHRONIZE|MUTEX_MODIFY_STATE,0,LockName);
        if(Mutex)View=static_cast<const uint8*>(MapViewOfFile(Mapping,FILE_MAP_READ,0,0,TSIR::Size));
        if(!View){Close();return false;}return true;
    }
    bool Copy(){
        if(!View)return false;
        const DWORD R=WaitForSingleObject(Mutex,0);
        if(R==WAIT_ABANDONED){ReleaseMutex(Mutex);return false;} // A writer may have died mid-frame.
        if(R!=WAIT_OBJECT_0)return false;
        FMemory::Memcpy(Bytes.GetData(),View,TSIR::Size);
        ReleaseMutex(Mutex);return true;
    }
};

// Slate screen-space image bypasses scene lighting, exposure and material fallback.
class SP1PixelImage : public SCompoundWidget {
public:
    SLATE_BEGIN_ARGS(SP1PixelImage){}
        SLATE_ARGUMENT(TWeakObjectPtr<AThermoLiveIRActor>,Owner)
        SLATE_ARGUMENT(TSharedPtr<FSlateBrush>,Brush)
    SLATE_END_ARGS()
    void Construct(const FArguments& Args){
        Owner=Args._Owner; ImageBrush=Args._Brush;
        ChildSlot[SNew(SImage).Image(ImageBrush.Get()).Visibility(EVisibility::HitTestInvisible)];
    }
    virtual FReply OnMouseMove(const FGeometry& G,const FPointerEvent& E) override {
        if(auto* A=Owner.Get()){
            const FVector2D P=G.AbsoluteToLocal(E.GetScreenSpacePosition());
            const FVector2D S=G.GetLocalSize();
            if(S.X>0&&S.Y>0&&P.X>=0&&P.Y>=0&&P.X<S.X&&P.Y<S.Y)A->SetHover(FMath::FloorToInt(P.X/S.X*160),FMath::FloorToInt(P.Y/S.Y*120));
            else A->SetHover(-1,-1);
        }return FReply::Unhandled();
    }
    virtual void OnMouseLeave(const FPointerEvent& E) override {if(auto* A=Owner.Get())A->SetHover(-1,-1);SCompoundWidget::OnMouseLeave(E);}
private:
    TWeakObjectPtr<AThermoLiveIRActor> Owner;
    TSharedPtr<FSlateBrush> ImageBrush;
};

AThermoLiveIRActor::AThermoLiveIRActor(){PrimaryActorTick.bCanEverTick=true;RootComponent=CreateDefaultSubobject<USceneComponent>(TEXT("Root"));}
AThermoLiveIRActor::~AThermoLiveIRActor()=default;
void AThermoLiveIRActor::BeginPlay(){
    Super::BeginPlay();
    Receiver=MakeShared<FTSIRReceiver>(); Codes.SetNumZeroed(TSIR::Count);
    Pending=MakeShared<std::atomic<bool>,ESPMode::ThreadSafe>(false);
    ThermalTexture=UTexture2D::CreateTransient(160,120,PF_B8G8R8A8);
    if(!ThermalTexture){Status=TEXT("TEXTURE INIT FAILED");return;}
    ThermalTexture->SRGB=true;ThermalTexture->Filter=TF_Nearest;ThermalTexture->NeverStream=true;ThermalTexture->UpdateResource();
    RateStart=FPlatformTime::Seconds();NextLog=RateStart+5;BuildOverlay();
}
void AThermoLiveIRActor::EndPlay(const EEndPlayReason::Type Reason){
    if(Viewport.IsValid()&&Overlay.IsValid())Viewport->RemoveViewportWidgetContent(Overlay.ToSharedRef());
    Overlay.Reset();Brush.Reset();Receiver.Reset();
    UE_LOG(LogThermoLiveIR,Display,TEXT("P1_NATIVE_STOP accepted=%lld skipped=%lld rejected=%lld"),AcceptedFrames,SkippedFrames,RejectedFrames);
    Super::EndPlay(Reason);
}
bool AThermoLiveIRActor::SetDisplayRange(float Low,float High){if(!FMath::IsFinite(Low)||!FMath::IsFinite(High)||High<=Low)return false;LowC=Low;HighC=High;return true;}
bool AThermoLiveIRActor::IsFresh() const {return Session!=0&&AgeMs>=0&&AgeMs<=1000&&FPlatformTime::Seconds()-LastReceive<=StaleSeconds;}
bool AThermoLiveIRActor::GetPixel(int32 X,int32 Y,int32& RawCode,float& CandidateC) const {
    RawCode=0;CandidateC=0;
    if(!IsFresh()||X<0||X>=160||Y<0||Y>=120||Codes.Num()!=19200)return false;
    RawCode=Codes[Y*160+X];CandidateC=float(TSIR::celsius(uint16(RawCode)));return true;
}
void AThermoLiveIRActor::RefreshStatus(double Now){
    if(Session){const uint64 T=NowNs();AgeMs=T>=LastStamp?float(double(T-LastStamp)/1e6):(LastStamp-T<=ClockToleranceNs?0.f:-1.f);}
    Status=IsFresh()?(Source==1?TEXT("LIVE / UNCORRECTED"):Source==2?TEXT("REPLAY / NOT LIVE"):TEXT("SYNTHETIC TEST / NOT LIVE")):(Session?TEXT("STALE / IMAGE HIDDEN"):TEXT("WAITING FOR FRAME"));
    if(Now-RateStart>=1){ReceiveFPS=float(double(AcceptedFrames-RateCount)/(Now-RateStart));UploadFPS=float(double(CompletedUploads-RateUploadCount)/(Now-RateStart));RateCount=AcceptedFrames;RateUploadCount=CompletedUploads;RateStart=Now;}
}
void AThermoLiveIRActor::Tick(float DeltaSeconds){
    Super::Tick(DeltaSeconds); if(!Receiver||!ThermalTexture)return;
    const double Now=FPlatformTime::Seconds();
    if(!Overlay.IsValid())BuildOverlay();
    if(!Receiver->View&&Now>=NextOpen){NextOpen=Now+0.5;Receiver->Open();}
    if(Pending.IsValid()&&!Pending->load())CompletedUploads=AcceptedFrames;
    if(ThermalTexture->GetResource()&&Pending.IsValid()&&!Pending->load()&&Receiver->Copy()){
        const uint8* P=Receiver->Bytes.GetData();TSIR::Meta M;
        // Ignore repeated frames without recalculating the checksum every game tick.
        const uint64 S=TSIR::u64(P+36),Q=TSIR::u64(P+20);
        if(S&&Q&&(S!=ExaminedSession||Q!=ExaminedSequence)){
            ExaminedSession=S;ExaminedSequence=Q;
            const uint64 T=NowNs();
            if(!TSIR::parse(P,Receiver->Bytes.Num(),M)||(M.stamp>T?M.stamp-T>ClockToleranceNs:T-M.stamp>1000000000ull)||(M.session==Session&&M.seq<=Sequence))++RejectedFrames;
            else {
                if(Session==M.session&&M.seq>Sequence+1)SkippedFrames+=int64(M.seq-Sequence-1);
                Session=M.session;Sequence=M.seq;LastStamp=M.stamp;Source=M.source;LastReceive=Now;
                double Total=0;MinC=10000;MaxC=-10000;
                for(int32 I=0;I<19200;++I){Codes[I]=TSIR::u16(P+64+2*I);const float C=float(TSIR::celsius(Codes[I]));MinC=FMath::Min(MinC,C);MaxC=FMath::Max(MaxC,C);Total+=C;}
                MeanC=float(Total/19200);Upload();++AcceptedFrames;
                if(AcceptedFrames==1)UE_LOG(LogThermoLiveIR,Display,TEXT("P1_NATIVE_FIRST_FRAME source=%u seq=%llu session=%llu min=%.4f max=%.4f"),Source,Sequence,Session,MinC,MaxC);
            }
        }
    }
    RefreshStatus(Now);
    if(Now>=NextLog){NextLog=Now+5;UE_LOG(LogThermoLiveIR,Display,TEXT("P1_NATIVE status=%s accepted=%lld upload_cleanup=%lld skipped=%lld rejected=%lld receive_fps=%.2f upload_cleanup_fps=%.2f age_ms=%.1f seq=%llu"),*Status,AcceptedFrames,CompletedUploads,SkippedFrames,RejectedFrames,ReceiveFPS,UploadFPS,AgeMs,Sequence);}
}
void AThermoLiveIRActor::Upload(){
    // CPU false-colour LUT; native raw codes retained separately. BGRA bytes are sRGB.
    const double Lo=FMath::IsFinite(LowC)?double(LowC):5.0,Hi=FMath::IsFinite(HighC)&&HighC>Lo?double(HighC):Lo+30.0;
    uint8* B=new uint8[19200*4];
    for(int32 I=0;I<19200;++I){
        const auto C=TSIR::palette((TSIR::celsius(Codes[I])-Lo)/(Hi-Lo),bGrayscale);
        B[4*I]=C.b;B[4*I+1]=C.g;B[4*I+2]=C.r;B[4*I+3]=255;
    }
    auto* Region=new FUpdateTextureRegion2D(0,0,0,0,160,120);
    auto Flag=Pending;Flag->store(true);
    ThermalTexture->UpdateTextureRegions(0,1,Region,160*4,4,B,[Flag](uint8* Data,const FUpdateTextureRegion2D* Regions){delete[] Data;delete Regions;Flag->store(false);});
}
FText AThermoLiveIRActor::InfoText() const {
    if(!IsFresh())return FText::FromString(Status+TEXT(" | start producer or check connection"));
    return FText::FromString(FString::Printf(TEXT("%s | %.1f receive / %.1f upload FPS | age %.0f ms | skipped %lld\nMin %.2f C   Mean %.2f C   Max %.2f C   |   Scale %.1f to %.1f C"),*Status,ReceiveFPS,UploadFPS,AgeMs,SkippedFrames,MinC,MeanC,MaxC,LowC,HighC));
}
FText AThermoLiveIRActor::PixelText() const {
    int32 Code;float C;
    return FText::FromString(GetPixel(HoverX,HoverY,Code,C)?FString::Printf(TEXT("Pixel (%d, %d)  raw %d  candidate %.3f C"),HoverX,HoverY,Code,C):TEXT("Hover over image for raw code and candidate temperature (Shift+F1 in PIE)"));
}
void AThermoLiveIRActor::BuildOverlay(){
    if(Overlay.IsValid()||!ThermalTexture||!GetWorld()||!GetWorld()->GetGameInstance())return;
    auto* V=GetWorld()->GetGameInstance()->GetGameViewportClient();if(!V)return;
    Viewport=V;Brush=MakeShared<FSlateBrush>();Brush->SetResourceObject(ThermalTexture);Brush->DrawAs=ESlateBrushDrawType::Image;Brush->ImageSize=FVector2D(640,480);
    TWeakObjectPtr<AThermoLiveIRActor> Weak(this);
    auto Legend=SNew(SHorizontalBox);
    for(int32 I=0;I<32;++I){
        Legend->AddSlot().FillWidth(1)[SNew(SBorder).Padding(0).BorderImage(FCoreStyle::Get().GetBrush("WhiteBrush"))
            .BorderBackgroundColor_Lambda([Weak,I](){const auto C=TSIR::palette(double(I)/31.0,Weak.IsValid()&&Weak->bGrayscale);return FSlateColor(FLinearColor(FColor(C.r,C.g,C.b)));})];
    }
    Overlay=SNew(SBorder).BorderImage(FCoreStyle::Get().GetBrush("WhiteBrush")).BorderBackgroundColor(FLinearColor(0.015f,0.015f,0.015f,1)).HAlign(HAlign_Center).VAlign(VAlign_Center).Padding(12)
    [SNew(SVerticalBox)
        +SVerticalBox::Slot().AutoHeight().Padding(0,0,0,8)[SNew(STextBlock).Text(FText::FromString(TEXT("ThermoScene | P1 building thermography laboratory")))]
        +SVerticalBox::Slot().AutoHeight()[SNew(SBox).WidthOverride(640).HeightOverride(480)[SNew(SP1PixelImage).Owner(Weak).Brush(Brush).Visibility_Lambda([Weak](){return Weak.IsValid()&&Weak->IsFresh()?EVisibility::Visible:EVisibility::Hidden;})]]
        +SVerticalBox::Slot().AutoHeight().Padding(0,4)[SNew(SBox).HeightOverride(12)[Legend]]
        +SVerticalBox::Slot().AutoHeight().Padding(0,4)[SNew(STextBlock).Text_Lambda([Weak](){return Weak.IsValid()?Weak->InfoText():FText::GetEmpty();})]
        +SVerticalBox::Slot().AutoHeight()[SNew(STextBlock).Text_Lambda([Weak](){return Weak.IsValid()?Weak->PixelText():FText::GetEmpty();})]
        +SVerticalBox::Slot().AutoHeight().Padding(0,8)[SNew(SHorizontalBox)
            +SHorizontalBox::Slot().AutoWidth().Padding(4)[SNew(SButton).Text(FText::FromString(TEXT("Palette / gray"))).OnClicked_Lambda([Weak](){if(Weak.IsValid())Weak->bGrayscale=!Weak->bGrayscale;return FReply::Handled();})]
            +SHorizontalBox::Slot().AutoWidth().Padding(4)[SNew(SButton).Text(FText::FromString(TEXT("5–35 C"))).OnClicked_Lambda([Weak](){if(Weak.IsValid())Weak->SetDisplayRange(5,35);return FReply::Handled();})]
            +SHorizontalBox::Slot().AutoWidth().Padding(4)[SNew(SButton).Text(FText::FromString(TEXT("15–30 C"))).OnClicked_Lambda([Weak](){if(Weak.IsValid())Weak->SetDisplayRange(15,30);return FReply::Handled();})]
        ]
        +SVerticalBox::Slot().AutoHeight()[SNew(STextBlock).Text(FText::FromString(TEXT("160 x 120 detector | candidate raw/64 - 273.15 | not calibrated")))]
    ];
    V->AddViewportWidgetContent(Overlay.ToSharedRef(),100);
}
