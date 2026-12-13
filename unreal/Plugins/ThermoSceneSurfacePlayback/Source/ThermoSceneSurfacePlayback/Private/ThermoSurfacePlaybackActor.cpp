#include "ThermoSurfacePlaybackActor.h"
#include "ProceduralMeshComponent.h"
#include "Materials/MaterialInterface.h"
#include "Materials/MaterialParameters.h"
#include "Materials/MaterialInstanceDynamic.h"
#include "Misc/Paths.h"
#include "Misc/FileHelper.h"
#include "Dom/JsonObject.h"
#include "Serialization/JsonReader.h"
#include "Serialization/JsonSerializer.h"
#include "Modules/ModuleManager.h"

IMPLEMENT_MODULE(FDefaultModuleImpl, ThermoSceneSurfacePlayback)
DEFINE_LOG_CATEGORY_STATIC(LogThermoSurface, Log, All);
namespace
{
constexpr int32 NS = 29;
constexpr int32 NT = 144;
const FName ColorParameter(TEXT("ThermalColor"));
struct FSectionData { FString Id; TArray<FVector> Vertices; TArray<int32> Indices; TArray<FVector> Normals; };

bool ReadFinite(const TSharedPtr<FJsonValue>& V, double& N)
{
    return V.IsValid() && V->Type == EJson::Number && V->TryGetNumber(N) && FMath::IsFinite(N);
}
bool ReadMatrix(const TSharedPtr<FJsonObject>& Obj, const TCHAR* Key, TArray<double>& Out)
{
    const TArray<TSharedPtr<FJsonValue>>* Rows = nullptr;
    if (!Obj->TryGetArrayField(Key, Rows) || !Rows || Rows->Num()!=NT) return false;
    Out.Reset(NT*NS);
    for (const auto& Row : *Rows)
    {
        if (!Row.IsValid() || Row->Type != EJson::Array || Row->AsArray().Num()!=NS) return false;
        for (const auto& Val : Row->AsArray())
        {
            double X;
            if (!ReadFinite(Val,X) || FMath::Abs(X)>1.e5) return false;
            Out.Add(X);
        }
    }
    return true;
}
FLinearColor Palette(float Value, float Lo, float Hi)
{
    static const FColor Colors[] = {FColor(10,10,35),FColor(35,28,92),FColor(99,36,125),FColor(174,49,94),FColor(231,91,60),FColor(250,166,63),FColor(251,234,155),FColor(255,255,245)};
    const float X = FMath::Clamp((Value-Lo)/(Hi-Lo),0.0f,1.0f)*7.0f;
    const int32 I = FMath::Min(FMath::FloorToInt(X),6);
    const float W=X-I;
    // Match the offline palette's interpolation in 8-bit sRGB before decoding to linear.
    const FColor C(uint8(FMath::RoundToInt(FMath::Lerp(float(Colors[I].R),float(Colors[I+1].R),W))),
                   uint8(FMath::RoundToInt(FMath::Lerp(float(Colors[I].G),float(Colors[I+1].G),W))),
                   uint8(FMath::RoundToInt(FMath::Lerp(float(Colors[I].B),float(Colors[I+1].B),W))));
    return FLinearColor::FromSRGBColor(C);
}
}

AThermoSurfacePlaybackActor::AThermoSurfacePlaybackActor()
{
    PrimaryActorTick.bCanEverTick = true;
    SurfaceMesh = CreateDefaultSubobject<UProceduralMeshComponent>(TEXT("ThermalSurfaceMesh"));
    SetRootComponent(SurfaceMesh);
    SurfaceMesh->SetCollisionEnabled(ECollisionEnabled::NoCollision);
    SurfaceMesh->SetCastShadow(false);
}
void AThermoSurfacePlaybackActor::BeginPlay() { Super::BeginPlay(); LoadPlayback(); }
void AThermoSurfacePlaybackActor::RebuildPreview() { LoadPlayback(); }
bool AThermoSurfacePlaybackActor::Fail(const FString& Reason)
{
    bLoaded=false; bPlaying=false; LoadStatus=Reason; SurfaceMesh->ClearAllMeshSections();
    SectionMaterials.Reset(); Times.Reset(); Physical.Reset(); Apparent.Reset(); Radiance.Reset(); SurfaceIds.Reset();
    UE_LOG(LogThermoSurface, Error, TEXT("EP10A: %s"), *Reason); return false;
}
bool AThermoSurfacePlaybackActor::LoadPlayback()
{
    if (!ThermalMaterial) return Fail(TEXT("Assign the unlit two-sided ThermalMaterial first."));
    FLinearColor ParameterValue;
    if(!ThermalMaterial->GetVectorParameterValue(FHashedMaterialParameterInfo(FMaterialParameterInfo(ColorParameter,EMaterialParameterAssociation::GlobalParameter,INDEX_NONE)),ParameterValue,false)) return Fail(TEXT("ThermalMaterial has no ThermalColor vector parameter."));
    // This is a content-relative, local data file, not a UAsset.
    if (!FPaths::IsRelative(PayloadRelativeToContent) || PayloadRelativeToContent.Contains(TEXT(".."))) return Fail(TEXT("Invalid content-relative payload path"));
    FString Json;
    if (!FFileHelper::LoadFileToString(Json,*FPaths::Combine(FPaths::ProjectContentDir(),PayloadRelativeToContent))) return Fail(TEXT("Cannot read playback JSON"));
    TSharedPtr<FJsonObject> Root;
    const TSharedRef<TJsonReader<>> Reader = TJsonReaderFactory<>::Create(Json);
    if (!FJsonSerializer::Deserialize(Reader,Root) || !Root.IsValid()) return Fail(TEXT("Invalid JSON"));
    double Schema=0;
    if (!Root->TryGetNumberField(TEXT("schema_version"),Schema) || Schema!=1) return Fail(TEXT("Invalid schema"));
    const TArray<TSharedPtr<FJsonValue>>* Grid=nullptr;
    const TArray<TSharedPtr<FJsonValue>>* Sections=nullptr;
    const TArray<TSharedPtr<FJsonValue>>* Ids=nullptr;
    if(!Root->TryGetArrayField(TEXT("surface_ids"),Ids)||!Ids||Ids->Num()!=NS) return Fail(TEXT("Missing surface ID registry"));
    if (!Root->TryGetArrayField(TEXT("time_s"),Grid) || !Grid || Grid->Num()!=NT || !Root->TryGetArrayField(TEXT("sections"),Sections) || !Sections || Sections->Num()!=NS+1) return Fail(TEXT("Invalid time or section inventory"));
    TArray<double> NewTimes,NewP,NewA,NewL;
    for (int32 I=0;I<NT;++I) { double V; if (!ReadFinite((*Grid)[I],V)||V!=600.0*(I+1)) return Fail(TEXT("Invalid time grid")); NewTimes.Add(V); }
    if (!ReadMatrix(Root,TEXT("physical_C"),NewP)||!ReadMatrix(Root,TEXT("apparent_C"),NewA)||!ReadMatrix(Root,TEXT("leaving_band_W_m2_sr"),NewL)) return Fail(TEXT("Invalid sample matrix"));
    for(int32 I=0;I<NewP.Num();++I) if(NewP[I]<=-273.15 || NewA[I]<=-273.15 || NewL[I]<=0) return Fail(TEXT("Invalid physical sample"));
    TArray<FSectionData> Data; TSet<FString> Seen;
    for (int32 I=0;I<Sections->Num();++I)
    {
        const auto& Val=(*Sections)[I];
        if (!Val.IsValid()||Val->Type!=EJson::Object) return Fail(TEXT("Invalid section"));
        auto Obj=Val->AsObject(); FSectionData D;
        const TArray<TSharedPtr<FJsonValue>>* Verts=nullptr;
        if (!Obj.IsValid()||!Obj->TryGetStringField(TEXT("id"),D.Id)||D.Id.IsEmpty()||Seen.Contains(D.Id)||!Obj->TryGetArrayField(TEXT("vertices_cm"),Verts)||!Verts||Verts->Num()==0||Verts->Num()%3!=0||Verts->Num()>300000) return Fail(TEXT("Invalid section metadata or vertices"));
        if ((I==NS && D.Id!=TEXT("unmodelled_source_remainder"))||(I<NS && !D.Id.StartsWith(TEXT("proxy-exterior-")))) return Fail(TEXT("Unexpected surface ID"));
        if(I<NS && (!(*Ids)[I].IsValid() || (*Ids)[I]->Type!=EJson::String || (*Ids)[I]->AsString()!=D.Id)) return Fail(TEXT("Surface/channel registry mismatch"));
        Seen.Add(D.Id);
        for (const auto& V : *Verts)
        {
            if(!V.IsValid()||V->Type!=EJson::Array||V->AsArray().Num()!=3) return Fail(TEXT("Malformed vertex"));
            double C[3]; for(int32 J=0;J<3;++J) if(!ReadFinite(V->AsArray()[J],C[J])||FMath::Abs(C[J])>1.e7) return Fail(TEXT("Invalid vertex coordinate"));
            D.Indices.Add(D.Vertices.Num()); D.Vertices.Add(FVector(C[0],C[1],C[2]));
        }
        for(int32 J=0;J<D.Vertices.Num();J+=3)
        {
            FVector N=FVector::CrossProduct(D.Vertices[J+1]-D.Vertices[J],D.Vertices[J+2]-D.Vertices[J]);
            const double M=N.Size(); if(!FMath::IsFinite(M)||M<=0) return Fail(TEXT("Degenerate render triangle"));
            N/=M; D.Normals.Add(N);D.Normals.Add(N);D.Normals.Add(N);
        }
        Data.Add(MoveTemp(D));
    }
    SurfaceMesh->ClearAllMeshSections(); SectionMaterials.Reset(); SurfaceIds.Reset();
    const TArray<FVector2D> UV; const TArray<FLinearColor> Colors; const TArray<FProcMeshTangent> Tangents;
    for (int32 I=0;I<Data.Num();++I)
    {
        auto& D=Data[I];
        SurfaceMesh->CreateMeshSection_LinearColor(I,D.Vertices,D.Indices,D.Normals,UV,Colors,Tangents,false,false);
        auto* MID=UMaterialInstanceDynamic::Create(ThermalMaterial,this);
        if(!MID) return Fail(TEXT("Failed to create material instance"));
        SurfaceMesh->SetMaterial(I,MID); SectionMaterials.Add(MID);
        if(I<NS) SurfaceIds.Add(D.Id); else MID->SetVectorParameterValue(ColorParameter,FLinearColor::FromSRGBColor(FColor(110,110,110)));
    }
    Times=MoveTemp(NewTimes); Physical=MoveTemp(NewP); Apparent=MoveTemp(NewA); Radiance=MoveTemp(NewL); bLoaded=true;
    if(!FMath::IsFinite(PlaybackTimeSeconds)) PlaybackTimeSeconds=43200;
    PlaybackTimeSeconds=FMath::Clamp(PlaybackTimeSeconds,600.f,86400.f); UpdateColors();
    LoadStatus=TEXT("PASS_EP10A_loaded_29_surfaces_144_samples (live geometry and display still require inspection)");
    UE_LOG(LogThermoSurface, Display, TEXT("%s"),*LoadStatus); return true;
}
bool AThermoSurfacePlaybackActor::Sample(int32 Surface,float Seconds,float& P,float& A,float& L) const
{
    P=A=L=0;
    if(!bLoaded||Surface<0||Surface>=NS||!FMath::IsFinite(Seconds)||Seconds<600||Seconds>86400) return false;
    const double X=(double(Seconds)-600.)/600.;const int32 I=FMath::Clamp(FMath::FloorToInt(X),0,NT-1);const int32 J=FMath::Min(I+1,NT-1);const double W=X-I;
    P=float(FMath::Lerp(Physical[I*NS+Surface],Physical[J*NS+Surface],W));
    A=float(FMath::Lerp(Apparent[I*NS+Surface],Apparent[J*NS+Surface],W));
    L=float(FMath::Lerp(Radiance[I*NS+Surface],Radiance[J*NS+Surface],W)); return true;
}
bool AThermoSurfacePlaybackActor::GetSurfaceSample(const FString& Id,float Seconds,float& P,float& A,float& L) const { return Sample(SurfaceIds.IndexOfByKey(Id),Seconds,P,A,L); }
bool AThermoSurfacePlaybackActor::SetPlaybackTime(float Seconds) { if(!bLoaded||!FMath::IsFinite(Seconds)||Seconds<600||Seconds>86400) return false;PlaybackTimeSeconds=Seconds;UpdateColors();return true; }
void AThermoSurfacePlaybackActor::SetDisplayMode(EThermoSurfaceDisplay Mode) { DisplayMode=Mode;UpdateColors(); }
void AThermoSurfacePlaybackActor::UpdateColors()
{
    if(!bLoaded||SectionMaterials.Num()!=NS+1) return;
    for(int32 I=0;I<NS;++I)
    {
        float P,A,L;if(!Sample(I,PlaybackTimeSeconds,P,A,L)) return;
        const bool R=DisplayMode==EThermoSurfaceDisplay::LeavingBandRadiance;
        const float V=R?L:(DisplayMode==EThermoSurfaceDisplay::ApparentBlackbodyTemperature?A:P);
        SectionMaterials[I]->SetVectorParameterValue(ColorParameter,Palette(V,R?20.f:-10.f,R?80.f:40.f));
    }
}
void AThermoSurfacePlaybackActor::Tick(float DeltaSeconds)
{
    Super::Tick(DeltaSeconds); if(!bLoaded||!bPlaying||!FMath::IsFinite(SimulatedSecondsPerRealSecond)||SimulatedSecondsPerRealSecond<0) return;
    float T=PlaybackTimeSeconds+DeltaSeconds*SimulatedSecondsPerRealSecond;
    if(T>86400.f) { if(bLoop) T=600.f+FMath::Fmod(T-600.f,85800.f); else {T=86400.f;bPlaying=false;} }
    SetPlaybackTime(T);
}
